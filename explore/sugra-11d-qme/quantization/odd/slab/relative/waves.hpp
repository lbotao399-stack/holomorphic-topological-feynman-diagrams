#pragma once
#include "../../type-i/noncurrent/matrix.hpp"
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
  int r = 0; // Distinguished last slots, used at degree seven.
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
      if (g.r) {
        x.u[4] = i < g.l() ? 0 : 1;
        int at = 0;
        while (at < 4 && !x.p[at])
          at++;
        if (at == 4) {
          x.p[0] = 1;
          at = 0;
        }
        x.u[at] = md(x.u[at] - dot(x.p, x.u) * inv(x.p[at]));
      } else
        for (int j = 0; j < 5; j++)
          if (x.p[j]) {
            x.u[j] = md(x.u[j] - dot(x.p, x.u) * inv(x.p[j]));
            break;
          }
      assert(!dot(x.p, x.u));
    }
  }
  if (g.r)
    w[g.k()].p = {0, 0, 0, 0, 1};
  if (g.d % 2 == 0)
    w[g.k() + 2] = w[g.k() + 1];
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
  array<uint16_t, 4> masks;
  array<uint8_t, 9> pairs;
  auto operator<=>(const Move &) const = default;
};
struct Term {
  uint16_t id[13];
  uint8_t factor;
};
using Column = vector<Term>;
struct Minor {
  int msk, order, slot[5], cut[5];
};
struct Basis : Shape {
  vector<Column> cols;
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
  void load(const Waves &w, int lane) {
    Vec labels[16];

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
    bool simple = r || gen() % 4 || h() >= 7;
    if (r) {
      assert(d % 2 && d > r && d <= r + 4);
      for (int i = l(); i < h(); i++)
        put(k(), 4 + i);
      for (int i = 0; i < d - r; i++)
        put(k(), i);
      put(k() + 1, 0);
      put(k() + 2, 0);
    } else if (simple) {
      put(k(), 0);
      put(k() + 1, 0);
      if (d % 2)
        put(k() + 2, 0);
      else {
        put(k(), 1);
        put(k() + 2, 1);
      }
    }
    Row priority(m());
    iota(priority.begin(), priority.end(), 0);
    for (int t = priority.size() - 1; t > 0; t--)
      swap(priority[t], priority[gen() % (t + 1)]);
    if (gen() % 4)
      stable_sort(priority.begin(), priority.end(),
                  [&](int i, int j) { return u[i] > u[j]; });
    for (int i : priority)
      while (u[i]) {
        int opts[32], nr = 0;
        for (int j = 0; j < 4 + h(); j++) {
          if (fill[j] >= (j < 4 ? 5 : 1) || (masks[j] & (1 << i)) || j == 4 + i)
            continue;
          for (int z = 0; z < (j < 4 ? 5 : 1) - fill[j]; z++)
            opts[nr++] = j;
        }
        if (!nr)
          return false;
        put(i, opts[gen() % nr]);
      }
    vector<pair<Row, int>> projected;
    Row l(labels, labels + 20 + h());
    if (simple)
      projected.push_back({l, 1});
    else {
      int p = int(find(l.begin(), l.end(), k()) - l.begin());
      int a = int(find(l.begin(), l.end(), k() + 1) - l.begin());
      int b = int(find(l.begin(), l.end(), k() + 2) - l.begin());
      if (d % 2) {
        for (int i = 0; i < 3; i++) {
          projected.push_back({l, 1});
          swap(l[a], l[b]);
          projected.push_back({l, -1});
          swap(l[p], l[a]);
        }
      } else {
        int q = int(find(l.begin() + p + 1, l.end(), k()) - l.begin());
        projected.push_back({l, 1});
        swap(l[p], l[a]);
        projected.push_back({l, -1});
        swap(l[q], l[b]);
        projected.push_back({l, 1});
        swap(l[p], l[a]);
        projected.push_back({l, -1});
      }
    }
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
      Term item{};
      for (int k = 0; k < 4; k++)
        item.id[k] = positions[t.masks[k]];
      for (int k = 0; k < h(); k++)
        item.id[k + 4] = k * m() + t.pairs[k];
      item.factor = logs.L[md(s * norm)];
      for (int k = 0; k < h() + 4; k++)
        id = id * 1000003 + item.id[k];
      id = id * 1000003 + item.factor;
      c.push_back(item);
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
            auto sum = vdupq_n_u8(t.factor);
            for (int i = 0; i < H + 4; i++)
              sum = vqaddq_u8(sum, vld1q_u8(tab[t.id[i]].v + j * 16));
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
            int s = t.factor;
            bool zero = false;
            for (int i = 0; i < H + 4; i++) {
              int v = tab[t.id[i]].v[j];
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
        v = md(v + scale * mult[j] * sums[j]);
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
    int tests = r ? dim + 20 : (h() < 7 ? dim * 7 / 5 + 12 : dim + 16);
    int aim = dim * 11 / 10 + 12, prev = -1, attempt = 0;
    while (int(cols.size()) < dim) {
      assert(++attempt < 100);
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
      Matrix a(n, tests);
      int mult[W];
      fill(mult, mult + W, 1);
      for (int l = 0; l < tests; l += W) {
        int len = min(W, tests - l);
        for (int j = 0; j < len; j++)
          load(sample(*this), j);
        eval(1, mult, a, 0, l, len);
      }
      Matrix b(tests, n);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < tests; j++)
          b.a[j][i] = a.a[i][j];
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
