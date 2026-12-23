#pragma once
#include "../bracket/linear.hpp"

#if defined(__aarch64__) && !defined(SCALAR)
#include <arm_neon.h>
#endif
using Vec = array<int, 5>;
inline int dot(const Vec &x, const Vec &y) {
  return md(inner_product(x.begin(), x.end(), y.begin(), 0));
}
inline Vec lin(const Vec &x, const Vec &y, int s = 1, int t = 1) {
  Vec a;
  for (int i = 0; i < 5; i++)
    a[i] = md(s * x[i] + t * y[i]);
  return a;
}
inline int sign(int i) { return 1 - 2 * (i & 1); }
struct Wave {
  Vec p{}, u{};
};
using Waves = array<Wave, 16>;
struct Shape {
  int d;

  Row x;
  int r;
  int primary = 0;
  int l() const { return h() - r - primary; }
  int h() const { return int(x.size()); }
  int U() const { return h(); }
  int m() const { return h() + 2; }
  int K() const { return h() + 1; }
  auto operator<=>(const Shape &) const = default;
  friend ostream &operator<<(ostream &o, const Shape &g) {
    o << g.d << " ";
    for (int i = 0; i < g.h(); i++) {
      if (i == g.l())
        o << "/";
      o << g.x[i];
    }
    if (g.primary)
      o << "." << g.primary;
    return o;
  }
};
Waves sample(const Shape &g) {
  Waves w;
  const int width = 5;
  Row chosen;
  for (int i = g.l(); i < g.h(); i++)
    chosen.push_back(i);
  int mask = 0;
  for (int i = 0; i < g.r; i++) {
    swap(chosen[i], chosen[i + gen() % (chosen.size() - i)]);
    mask |= 1 << chosen[i];
  }
  for (int i = 0; i < g.m(); i++) {
    for (int j = 0; j < width; j++)
      w[i].p[j] = gen() % P;

    if (i < g.h()) {
      auto &x = w[i];
      for (int j = 0; j < width; j++)
        x.u[j] = gen() % P;
      x.u[3] = (mask >> i) & 1;
      x.u[4] = i >= g.l() && !x.u[3];
      int at = 0;
      while (at < 3 && !x.p[at])
        at++;
      if (at == 3) {
        x.p[0] = 1;
        at = 0;
      }
      x.u[at] = md(x.u[at] - dot(x.p, x.u) * inv(x.p[at]));
      assert(!dot(x.p, x.u));
    }
  }
  w[g.U()].p = {0, 0, 0, 1, 0};
  w[g.K()].p = {0, 0, 0, 0, 1};
  return w;
}
// 3 generates F17*. Use 255 for zero and saturated addition.
struct Logs {
  Byte L[P]{}, E[16]{};
  Logs() {
    L[0] = 255;
    int b = 1;
    for (int i = 0; i < 16; i++) {
      L[b] = i;
      E[i] = b;
      b = md(b * 3);
    }
    assert(b == 1);
  }
} logs;
struct Lane {
  alignas(16) Byte v[W];
};
struct Move {
  array<uint16_t, 5> masks;
  uint16_t mark;
  array<uint8_t, 9> pairs;
  auto operator<=>(const Move &) const = default;
};
struct Term {
  uint16_t id[4];
};
struct Bundle {
  uint16_t pos[4]{};
  Byte len = 0, scale = 0;
};
using Column = vector<Term>;
struct Minor {
  int msk, order, slot[5], cut[5];
};
struct Basis : Shape {
  vector<Column> cols;
  using Choice = array<int, 4>;
  vector<Choice> choices;
  map<Choice, int> index;
  vector<array<Byte, 64>> values;
  int head = 0;
  int sector() const { return 10 * primary + r; }
  int rearrange(Choice &choice) const {
    int s = 1;
    auto order = [&](int &a, int &b) {
      if (a > b) {
        swap(a, b);
        s = -s;
      }
    };
    order(choice[0], choice[1]);
    if (sector() == 42) {
      order(choice[2], choice[3]);
      if (choice[0] > choice[2]) {
        swap(choice[0], choice[2]);
        swap(choice[1], choice[3]);
      }
    }
    return s;
  }
  void markers() {
    int n = primary + r;
    head = tab.size();
    Row order(n);
    iota(order.begin(), order.end(), 0);
    do {
      Choice q{};
      copy_n(order.begin(),
             sector() == 31   ? 2
             : sector() == 32 ? 3
                              : 4,
             q.begin());
      rearrange(q);
      if (index.count(q))
        continue;
      index[q] = int(choices.size());
      choices.push_back(q);
      tab.emplace_back();
      auto &v = values.emplace_back();
      auto [a, b, c, d] = q;
      v.fill(255);
      if (sector() == 31) {
        v[1 << a] = logs.L[1];
        v[1 << b] = logs.L[16];
      } else if (sector() == 32) {
        v[(1 << a) | (1 << c)] = logs.L[1];
        v[(1 << b) | (1 << c)] = logs.L[16];
      } else {
        assert(sector() == 42);
        for (int i : {a, b})
          for (int j : {c, d})
            v[(1 << i) | (1 << j)] = logs.L[(i == a) == (j == c) ? 1 : 16];
      }
    } while (next_permutation(order.begin(), order.end()));
  }

  vector<Bundle> bundles;
  unordered_map<uint64_t, uint16_t> ids;
  vector<Lane> packed;
  int g[W]{};
  uint16_t pack(uint16_t *src, int len, int offset = 0) {
    assert(len >= 1 && len <= 4);
    uint64_t key = len * 16 + offset;
    for (int i = 0; i < len; i++)
      key = (key << 12) | src[i];
    auto [it, fresh] = ids.try_emplace(key, bundles.size());
    if (fresh) {
      assert(bundles.size() < 65536);
      Bundle t;
      t.len = len;
      t.scale = offset;
      copy(src, src + len, t.pos);
      bundles.push_back(t);
    }
    return it->second;
  }
  void prepare() {
    packed.resize(bundles.size());
    for (int i = 0; i < (int)bundles.size(); i++) {
      auto &t = bundles[i];
#if defined(__aarch64__) && !defined(SCALAR)
      for (int l = 0; l < W; l += 16) {
        auto v = vdupq_n_u8(t.scale);
        for (int j = 0; j < t.len; j++)
          v = vqaddq_u8(v, vld1q_u8(tab[t.pos[j]].v + l));
        vst1q_u8(packed[i].v + l, v);
      }
#else
      for (int l = 0; l < W; l++) {
        int s = t.scale;
        for (int j = 0; j < t.len; j++)
          s += tab[t.pos[j]].v[l];
        packed[i].v[l] = min(255, s);
      }
#endif
    }
  }
  vector<Minor> minors;
  vector<int> positions;
  vector<Lane> tab;
  vector<Row> perms;
  set<uint64_t> marked;
  Basis(const Shape &g) : Shape(g) {
    assert(m() <= 15 && h() <= 9);
    positions.assign(1 << m(), -1);
    tab.resize(m() * h());
    for (int i = 0; i <= 5; i++)
      for (int mask = 0; mask < (1 << m()); mask++)
        if (__builtin_popcount(mask) == i) {
          positions[mask] = int(minors.size());
          Minor v{};
          v.msk = mask;
          v.order = i;
          for (int b = mask, j = 0; b; b &= b - 1, j++) {
            int z = __builtin_ctz(b);
            v.slot[j] = z;
            v.cut[j] = positions[mask ^ (1 << z)];
          }
          minors.push_back(v);
          if (i == 5) {
            positions[mask] = int(tab.size());
            tab.emplace_back();
          }
        }
    markers();
    Row a(m());
    iota(a.begin(), a.end(), 0);
    auto dfs = [&](auto &&recurse, int t) -> void {
      if (t == U()) {

        perms.push_back(a);
        return;
      }
      int end = t + 1;
      while (end < h() && end != l() && x[t] == x[end])
        end++;
      do {
        recurse(recurse, end);
      } while (next_permutation(a.begin() + t, a.begin() + end));
    };
    dfs(dfs, 0);
  }
  void load(const Waves &w, int lane) {
    Vec labels[16];
    g[lane] = 1;
    int mask = 0;
    for (int i = l(); i < h(); i++) {
      int u = dot(w[i].u, w[U()].p), k = dot(w[i].u, w[K()].p);
      assert(!u || !k);
      if (u)
        mask |= 1 << (i - l());
      g[lane] = md(g[lane] * (u + k));
    }
    if (g[lane])
      assert(__builtin_popcount(mask) == r);
    for (int i = 0; i < int(values.size()); i++)
      tab[i + head].v[lane] = values[i][mask];

    for (int i = 0; i < m(); i++)
      labels[i] = w[i].p;
    for (int i = 0; i < h(); i++)
      for (int j = 0; j < m(); j++)
        tab[i * m() + j].v[lane] = logs.L[dot(w[i].u, labels[j])];
    int minor[65536];
    minor[0] = 1;
    int out = m() * h(), at = 0;
    for (auto const &v : minors) {
      if (!v.order) {
        at++;
        continue;
      }
      int s = 0;
      for (int j = 0; j < v.order; j++)
        s += sign(v.order + j + 1) * minor[v.cut[j]] *
             labels[v.slot[j]][v.order - 1];
      minor[at++] = md(s);
      if (v.order == 5)
        tab[out++].v[lane] = logs.L[md(s)];
    }
  }
  bool generate() {
    int labels[40]{}, u[16]{};
    for (int i = 0; i < h(); i++)
      u[i] = 1 + x[i];
    u[U()] = sector() == 31;
    int fill[16]{}, masks[16]{};
    constexpr int D = 4;
    u[K()] = sector() != 42;
    int horizontal = 5 * D;
    auto put = [&](int i, int j) {
      masks[j] |= 1 << i;
      labels[(j < D ? 5 * j : horizontal + j - D) + fill[j]++] = i;
      --u[i];
      assert(u[i] >= 0);
    };
    assert(d == 4 && r >= 1 && r <= 2);
    if (u[K()])
      put(K(), 0);
    if (u[U()])
      put(U(), 0);
    Choice choice = choices[gen() % choices.size()];
    Row priority(m());
    iota(priority.begin(), priority.end(), 0);
    for (int t = priority.size() - 1; t > 0; t--)
      swap(priority[t], priority[gen() % (t + 1)]);
    if (gen() % 4)
      stable_sort(priority.begin(), priority.end(),
                  [&](int i, int j) { return u[i] > u[j]; });
    int bias = gen() % 3 ? 1 : 4;
    for (int i : priority)
      while (u[i]) {
        int opts[64], nr = 0;
        for (int j = 0; j < D + l(); j++) {
          if (fill[j] >= (j < D ? 5 : 1) || (masks[j] & (1 << i)) || j == D + i)
            continue;
          for (int z = 0; z < (j < D ? 5 - fill[j] : bias * (1 - fill[j])); z++)
            opts[nr++] = j;
        }
        if (!nr)
          return false;
        put(i, opts[gen() % nr]);
      }

    vector<pair<Move, int>> seq;
    seq.reserve(perms.size());
    for (const auto &a : perms) {
      int s = 1;
      for (int i = 0; i < h(); i++)
        for (int j = 0; j < i; j++)
          if (a[j] > a[i])
            s = -s;
      Move move{};
      for (int j = 0; j < horizontal; j++) {
        int pos = a[labels[j]];
        auto &ms = move.masks[j / 5];
        assert(!(ms & (1 << pos)));
        s *= sign(__builtin_popcount(ms >> (1 + pos)));
        ms |= 1 << pos;
      }
      sort(move.masks.begin(), move.masks.begin() + D);
      for (int i = 0; i < l(); i++)
        move.pairs[a[i]] = a[labels[horizontal + i]];
      Choice moved = choice;
      for (int j = 0; j < (sector() == 31 ? 2 : sector() == 32 ? 3 : 4); j++)
        moved[j] = a[l() + choice[j]] - l();
      s *= rearrange(moved);
      move.mark = index.at(moved);
      seq.push_back({move, s});
    }
    sort(seq.begin(), seq.end());
    Column c;
    uint64_t id = 0;
    int norm = 0;
    for (size_t i = 0; i < seq.size();) {
      int s = 0;
      size_t j = i;
      while (j < seq.size() && seq[i].first == seq[j].first)
        s += seq[j++].second;
      auto &t = seq[i].first;
      i = j;
      s = md(s);
      if (!s)
        continue;
      if (!norm)
        norm = inv(s);
      uint16_t raw[13];
      int count = 0;
      for (int j = 0; j < D; j++)
        raw[count++] = positions[t.masks[j]];
      raw[count++] = head + t.mark;
      for (int j = 0; j < l(); j++)
        raw[count++] = j * m() + t.pairs[j];
      int factor = logs.L[md(s * norm)];
      for (int j = 0; j < count; j++)
        id = id * 1000003 + raw[j];
      id = id * 1000003 + factor;
      int left = (count - 4) / 2;
      c.push_back({pack(raw, 2), pack(raw + 2, 2), pack(raw + 4, left, factor),
                   pack(raw + 4 + left, count - 4 - left)});
    }
    if (c.empty() || !marked.insert(id).second)
      return false;
    cols.push_back(std::move(c));
    return true;
  }
  template <int H>
  void eval(int scale, const int *mult, Matrix &res, int offset, int begin,
            int count) {
    assert(h() == H);
    prepare();
    for (auto const &c : cols) {
      alignas(16) unsigned short sums[W]{};
      for (size_t u = 0; u < c.size(); u += 4095) {
        size_t e = min(c.size(), u + 4095);
        unsigned short temp[W]{};

#if defined(__aarch64__) && !defined(SCALAR)
        auto lut = vld1q_u8(logs.E);
        uint16x8_t acc[W / 8]{};
        for (size_t z = u; z < e; z++) {
          auto const &t = c[z];
          for (int j = 0; j < W / 16; j++) {
            auto a = vqaddq_u8(vld1q_u8(packed[t.id[0]].v + j * 16),
                               vld1q_u8(packed[t.id[1]].v + j * 16));
            auto b = vqaddq_u8(vld1q_u8(packed[t.id[2]].v + j * 16),
                               vld1q_u8(packed[t.id[3]].v + j * 16));
            auto sum = vqaddq_u8(a, b);
            auto ite = vorrq_u8(vandq_u8(sum, vdupq_n_u8(15)),
                                vceqq_u8(sum, vdupq_n_u8(255)));
            auto values = vqtbl1q_u8(lut, ite);
            acc[2 * j] = vaddw_u8(acc[2 * j], vget_low_u8(values));
            acc[2 * j + 1] = vaddw_high_u8(acc[2 * j + 1], values);
          }
        }
        for (int k = 0; k < W / 8; k++)
          vst1q_u16(temp + 8 * k, acc[k]);
#else
        for (size_t z = u; z < e; z++)
          for (int j = 0; j < count; j++) {
            auto const &t = c[z];
            int s = 0;
            bool zero = false;
            for (auto id : t.id) {
              int v = packed[id].v[j];
              if (v == 255) {
                zero = true;
                break;
              }
              s += v;
            }
            if (!zero)
              temp[j] += logs.E[s % 16];
          }
#endif
        for (int j = 0; j < count; j++)
          sums[j] = md(sums[j] + temp[j]);
      }
      for (int j = 0; j < count; j++) {
        auto &v = res.a[offset][begin + j];
        v = md(v + scale * mult[j] * g[j] * sums[j]);
      }
      offset++;
    }
  }
  void eval(int scale, const int *mult, Matrix &res, int offset, int begin,
            int count) {
#define CASE(x)                                                                \
  case x:                                                                      \
    eval<x>(scale, mult, res, offset, begin, count);                           \
    break;
    switch (h()) {
      CASE(0)
      CASE(1)
      CASE(2)
      CASE(3) CASE(4) CASE(5) CASE(6) CASE(7) CASE(8) CASE(9) default : abort();
    }
#undef CASE
  }
  void build(int dim) {

    const int count = dim + 128;
    vector<Waves> probes(count);

    for (auto &w : probes) {
      do {
        w = sample(*this);
      } while (any_of(w.begin(), w.begin() + l(),
                      [](const Wave &v) { return v.u == Vec{}; }));
    }
    Matrix K(0, 0);
    vector<Column> chosen;
    int rounds = 0, stalled = 0;
    while (int(chosen.size()) < dim && rounds < 24 && stalled < 8) {
      int need = dim - int(chosen.size());
      int ask = rounds ? max({100, 2 * need, dim / 40}) : dim * 11 / 10 + 12;
      if (stalled >= 2)
        ask = max(ask, dim / 10 + 64);
      for (int tries = 0; int(cols.size()) < ask && tries < 50 * ask; tries++)
        generate();
      const int n = cols.size();
      if (!n)
        break;
      Matrix values(n, count);
      int mult[W];
      fill(mult, mult + W, 1);
      for (int l = 0; l < count; l += W) {
        int len = min(W, count - l);
        for (int j = 0; j < len; j++) {
          load(probes[l + j], j);
        }
        eval(1, mult, values, 0, l, len);
      }
      Row idx;
      if (!rounds)
        values.rank(&K, &idx);
      else {
        Matrix V(n, K.rows()), KT(count, K.rows());
        for (int i = 0; i < K.rows(); i++)
          for (int j = 0; j < count; j++)
            KT.a[j][i] = K.a[i][j];
        add_product(V, values, 0, KT, 0);
        Matrix L(0, 0);
        V.rank(&L, &idx);
        Matrix next(L.rows(), count);
        add_product(next, L, 0, K, 0);
        K = std::move(next);
      }
      for (int i : idx)
        chosen.push_back(std::move(cols[i]));
      cols.clear();
      assert(int(chosen.size()) <= dim);
      if (idx.empty())
        stalled++;
      else
        stalled = 0;
      rounds++;
      cerr << "basis " << *this << " " << n << " -> " << chosen.size() << "/"
           << dim << " " << timer() << endl;
    }
    if (int(chosen.size()) != dim)
      cerr << "partial " << *this << " " << chosen.size() << "/" << dim << endl;
    cols.swap(chosen);
  }
};
