#pragma once
#include "null.hpp"
void add_product(Matrix &, const Matrix &, int, const Matrix &, int);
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
  int flag = -1;
  int l() const { return h() - r; }
  int h() const { return int(x.size()); }
  int k() const { return h(); }
  int m() const { return h() + 3; }
  auto operator<=>(const Shape &) const = default;
  friend ostream &operator<<(ostream &o, const Shape &g) {
    o << g.d << " ";
    for (int i = 0; i < g.h(); i++) {
      if (i == g.l())
        o << "/";
      o << g.x[i];
    }
    if (g.flag >= 0)
      o << "." << g.flag;
    return o;
  }
};
Waves sample(const Shape &g) {
  Waves w;
  for (int i = 0; i < g.m(); i++) {
    for (int &v : w[i].p)
      v = gen() % P;

    if (i < g.h()) {
      auto &x = w[i];
      for (int &v : x.u)
        v = gen() % P;
      x.u[4] = i < g.l() ? 0 : 1;
      int at = 0;
      while (at < 4 && !x.p[at])
        at++;
      if (at == 4) {
        x.p[0] = 1;
        at = 0;
      }
      x.u[at] = md(x.u[at] - dot(x.p, x.u) * inv(x.p[at]));
      assert(!dot(x.p, x.u));
    }
  }
  w[g.k()].p = {0, 0, 0, 0, 1};
  if (g.d % 2 == 0)
    w[g.k() + 2] = w[g.k() + 1];
  if (g.r == 2 && g.flag == 1) {
    assert(g.r == 2 && g.x[g.l()] == 1 && g.x[g.l() + 1] == 2);
    for (int z : {1, -1}) {
      auto v = lin(w[g.l() + 1].p, w[g.l()].p, 1, z);
      if (v[0] == 0 && v[1] == 0 && v[2] == 0 && v[3] == 0)
        return sample(g);
    }
  }
  return w;
}
// Extract the graded pieces of a polynomial of degree two in the
// first distinguished momentum. Polarizations enter only by k(v).
Waves shifted(const Shape &g, const Waves &w, int z) {
  if (g.r == 1) {
    auto r = w;
    if (g.flag == 0)
      r[g.k() + 1].p = w[g.l()].p;
    return r;
  }
  if (g.flag < 0 || g.flag == 2)
    return w;
  auto r = w;
  auto &a = r[g.l()];
  a.p = lin(w[g.l() + 1].p, w[g.l()].p, 1, g.flag == 0 ? 0 : z);
  int t = 0;
  while (t < 4 && !a.p[t])
    t++;
  assert(t < 4);
  a.u[t] = md(a.u[t] - dot(a.u, a.p) * inv(a.p[t]));
  assert(!dot(a.u, a.p) && a.u[4] == 1);
  return r;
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
  array<uint16_t, 4> masks;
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
    Row a(m());
    iota(a.begin(), a.end(), 0);
    auto dfs = [&](auto &&recurse, int t) -> void {
      if (t == k()) {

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
  void load(const Waves &w, int lane, bool leading = false) {
    Vec labels[16];
    g[lane] = 1;
    for (int i = l(); i < h(); i++)
      g[lane] = md(g[lane] * dot(w[i].u, w[k()].p));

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
    if (leading) {
      assert(flag == 1 && r == 2);
      int A = l(), B = l() + 1;
      for (int i = 0; i < l(); i++)
        tab[i * m() + A].v[lane] = tab[i * m() + B].v[lane];
      for (auto &v : minors)
        if (v.order == 5 && (v.msk & (1 << A)) && !(v.msk & (1 << B))) {
          int to = positions[v.msk],
              from = positions[v.msk ^ (1 << A) ^ (1 << B)];
          tab[to].v[lane] = tab[from].v[lane];
        }
    }
  }

  // Four determinants and one pairing per vector. Young project the
  // remaining covectors against the relative momentum.
  bool generate() {
    int labels[32]{}, u[16]{};
    for (int i = 0; i < h(); i++)
      u[i] = 1 + x[i];
    u[k()] = d;
    u[k() + 1] = u[k() + 2] = 1;
    int fill[16]{}, masks[16]{};
    auto put = [&](int i, int j) {
      masks[j] |= 1 << i;
      labels[(j < 4 ? 5 * j : 16 + j) + fill[j]++] = i;
      u[i]--;
    };

    assert(d == 5 && 1 <= r && r <= 4);
    for (int i = l(); i < h(); i++)
      put(k(), 4 + i);
    for (int i = 0; i < d - r; i++)
      put(k(), i);
    put(k() + 1, 0);
    put(k() + 2, 0);
    if (r == 1 && flag == 1)
      put(l(), 0);
    if (r == 2 && flag >= 0) {
      assert(r == 2 && x[l()] == 1 && x[l() + 1] == 2 && flag <= 2);
      int dets[] = {0, 1, 2, 3};
      for (int j = 0; j < flag; j++) {
        swap(dets[j], dets[j + gen() % (4 - j)]);
        put(l(), dets[j]);
        put(l() + 1, dets[j]);
      }
    }
    Row priority(m());
    iota(priority.begin(), priority.end(), 0);
    for (int t = priority.size() - 1; t > 0; t--)
      swap(priority[t], priority[gen() % (t + 1)]);
    if (gen() % 4)
      stable_sort(priority.begin(), priority.end(),
                  [&](int i, int j) { return u[i] > u[j]; });
    int bias = (r <= 2 && h() == 8 && gen() % 3 == 0) ? 4 : 1;
    for (int i : priority)
      while (u[i]) {
        int opts[64], nr = 0;
        for (int j = 0; j < 4 + h(); j++) {
          if (fill[j] >= (j < 4 ? 5 : 1) || (masks[j] & (1 << i)) || j == 4 + i)
            continue;
          if (r == 1 && flag == 0 && j == 0 && i == l())
            continue;
          if (r == 2 && flag >= 0 && j < 4 && (i == l() || i == l() + 1) &&
              (masks[j] & (1 << (2 * l() + 1 - i))))
            continue;
          for (int z = 0; z < (j < 4 ? 5 - fill[j] : bias * (1 - fill[j])); z++)
            opts[nr++] = j;
        }
        if (!nr)
          return false;
        put(i, opts[gen() % nr]);
      }

    vector<pair<Row, int>> projected{{Row(labels, labels + 20 + h()), 1}};
    vector<pair<Move, int>> seq;
    seq.reserve(perms.size() * projected.size());
    for (auto const &a : perms) {
      int sg = 1;
      for (int i = 0; i < h(); i++)
        for (int j = 0; j < i; j++)
          if (a[j] > a[i])
            sg = -sg;
      for (auto const &[l0, s0] : projected) {
        int l[32];
        for (int j = 0; j < 20 + h(); j++) {
          l[j] = a[l0[j]];
          if (d % 2 == 0 && l[j] == k() + 2)
            l[j] = k() + 1;
        }
        int s = sg * s0;
        Move move{};
        for (int j = 0; j < 20; j++) {
          auto &ms = move.masks[j / 5];
          if (ms & (1 << l[j])) {
            s = 0;
            break;
          }
          s *= sign(__builtin_popcount(ms >> (1 + l[j])));
          ms |= 1 << l[j];
        }
        if (!s)
          continue;
        sort(move.masks.begin(), move.masks.end());
        for (int i = 0; i < h(); i++)
          move.pairs[a[i]] = l[20 + i];
        seq.push_back({move, s});
      }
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
      for (int j = 0; j < 4; j++)
        raw[j] = positions[t.masks[j]];
      for (int j = 0; j < h(); j++) {
        raw[j + 4] = j * m() + t.pairs[j];
        if (j >= this->l())
          assert(t.pairs[j] == k());
      }
      int factor = logs.L[md(s * norm)];
      for (int j = 0; j < h() + 4; j++)
        id = id * 1000003 + raw[j];
      id = id * 1000003 + factor;
      assert(this->l() >= 2 && this->l() <= 8);
      int left = this->l() / 2;
      c.push_back({pack(raw, 2), pack(raw + 2, 2), pack(raw + 4, left, factor),
                   pack(raw + 4 + left, this->l() - left)});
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
      if (c.empty()) {
        offset++;
        continue;
      }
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
    if (r == 3 || h() == 7) {
      build_fixed(dim);
      return;
    }
    const int count = dim + 128;
    vector<Waves> probes(count);
    for (auto &w : probes)
      w = sample(*this);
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
          if (r == 2 && flag == 1)
            load(probes[l + j], j, true);
          else
            load(shifted(*this, probes[l + j], 1), j);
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

  void build_fixed(int dim) {
    int tests = dim + (h() == 7 ? 96 : 128);
    int aim = dim * 11 / 10 + 12, prev = -1, attempt = 0;
    while (int(cols.size()) < dim) {
      if (++attempt > (h() == 7 ? 8 : dim > 9000 ? 4 : 12)) {
        cerr << "partial " << *this << " " << cols.size() << "/" << dim << endl;
        break;
      }
      int begin = int(cols.size());
      int stop = 0;
      for (; int(cols.size()) < aim && stop < max(100, (aim - begin) * 25);
           stop++)
        generate();
      int n = int(cols.size());
      if (n == begin) {
        cerr << "stuck " << *this << " at " << n << "/" << dim << endl;
        abort();
      }
      Matrix b(tests, n);
      int mult[W];
      fill(mult, mult + W, 1);
      for (int l = 0; l < tests; l += W) {
        int len = min(W, tests - l);
        Waves samples[W];
        for (int j = 0; j < len; j++)
          samples[j] = sample(*this);
        Matrix a(n, W);
        for (int j = 0; j < len; j++) {
          if (r == 2 && flag == 1)
            load(samples[j], j, true);
          else
            load(shifted(*this, samples[j], 1), j);
        }
        eval(1, mult, a, 0, 0, len);
        for (int i = 0; i < n; i++)
          for (int j = 0; j < len; j++)
            b.a[l + j][i] = a.a[i][j];
      }
      auto chosen = b.rank();
      assert(int(chosen.size()) <= dim);
      vector<Column> keep;
      for (int i : chosen)
        keep.push_back(std::move(cols[i]));
      cols.swap(keep);
      int u = cols.size();
      long long terms = 0;
      for (auto &c : cols)
        terms += c.size();
      cerr << "basis " << *this << " " << n << " -> " << u << "/" << dim
           << " terms " << terms << " " << timer() << endl;
      aim = u + max({25, (dim - u) * 2, dim / 12});
      if (prev == u)
        aim += dim / 4;
      prev = u;
    }
  }
};
