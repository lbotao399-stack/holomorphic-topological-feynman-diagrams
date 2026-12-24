#pragma once
#include "null.hpp"
void add_product(Matrix &, const Matrix &, int, const Matrix &, int);
#if defined(__aarch64__) && !defined(SCALAR)
#include <arm_neon.h>
#endif
using Vec = array<int, 5>;
using Waves = array<Vec, 10>;
#ifdef SCALARJET
constexpr int MARK = 0;
#else
constexpr int MARK = 1;
#endif
constexpr int MID = 9 - MARK;
inline int sign(int i) { return 1 - 2 * (i & 1); }
int parity(const Row &a) {
  int s = 1;
  for (int i = 1; i < int(a.size()); i++)
    for (int j = 0; j < i; j++)
      if (a[j] > a[i])
        s = -s;
  return s;
}
inline int det(const Vec &v, const Vec &w) {
  return md(v[0] * w[1] - v[1] * w[0]);
}
inline Vec fused(const Vec &v, const Vec &w, int z) {
  Vec r;
  for (int j = 0; j < 5; j++)
    r[j] = md(z * v[j] + w[j]);
  return r;
}
struct Shape {
  int r, p, q;
  Row x;
  int h() const { return int(x.size()); }
  int n() const { return h() - r - p - q; }
  int group(int i) const {
    return (i >= n()) + (i >= n() + p) + (i >= h() - r);
  }
  int weight(int g) const {
    int v = 0;
    for (int i = 0; i < h(); i++)
      if (group(i) == g)
        v += x[i];
    return v;
  }
  Row whole() const {
    Row t = x;
    sort(t.begin(), t.end());
    return t;
  }
  auto operator<=>(const Shape &) const = default;
  friend ostream &operator<<(ostream &o, const Shape &s) {
    o << s.r << s.p << s.q << " ";
    for (int t = 0; t < 4; t++) {
      if (t)
        o << "/";
      for (int i = 0; i < s.h(); i++)
        if (s.group(i) == t)
          o << s.x[i];
    }
    return o;
  }
};
Waves sample(const Shape &g) {
  Waves w{};
  for (int i = 0; i < g.h(); i++) {
    for (auto &v : w[i])
      v = gen() % P;
    while (!w[i][0] && !w[i][1]) {
      w[i][0] = gen() % P;
      w[i][1] = gen() % P;
    }
  }
  return w;
}
using Dims = map<Shape, int>;
Dims dims(int sector) {
  ifstream f("branch.table");
  Dims out;
  int r, p, q, h, value;
  string x, u, v, y;
  while (f >> r >> p >> q >> h >> x >> u >> v >> y >> value)
    if (sector < 0 || 100 * r + 10 * p + q == sector) {
      Shape s{r, p, q, {}};
      for (char c : x + u + v + y)
        if (c != '-')
          s.x.push_back(c >= 'A' ? 10 + c - 'A' : c - '0');
      assert(s.h() == h && value > 0);
      out[s] = value;
    }
  assert(f.eof() && !out.empty());
  return out;
}
struct Perm {
  array<Byte, 9> role{}, momentum{};
  int sg;
};
struct WedgePattern {
  int mark = -1;
  vector<Row> groups;
  Row free;
  vector<pair<int, int>> pairs;
  bool internal(int i) const {
    return find(free.begin(), free.end(), i) == free.end();
  }
  vector<Perm> perms(const Shape &src, const Shape &target) const {
    vector<Perm> out;
    assert(src.h() == target.h() && src.r == target.r && src.p == target.p &&
           src.q == target.q);
    if (src.whole() != target.whole())
      return out;
    Row a(src.h(), -1), m(src.h(), -1);
    Row fixed(src.h(), 0), prev(src.h(), -1);
    for (int i : free)
      fixed[i] = 1;

    for (auto &g : groups)
      if (g.size() > 1 && g[1] < src.n())
        prev[g[1]] = g[0];
    auto choose = [&](auto &&self, int i, int used) -> void {
      if (i < src.h()) {
        for (int j = 0; j < src.h(); j++)
          if (!(used >> j & 1) && src.group(i) == target.group(j) &&
              (!fixed[i] || src.x[i] == target.x[j]) &&
              (prev[i] < 0 || a[prev[i]] < j)) {
            a[i] = j;
            self(self, i + 1, used | (1 << j));
          }
        return;
      }
      int sg = parity(a);
      auto reorder = [&](auto &&recur, int t) -> void {
        if (t == int(groups.size())) {
          Perm v;
          for (int i = 0; i < src.h(); i++)
            v.role[i] = a[i], v.momentum[i] = fixed[i] ? a[i] : m[i];
          v.sg = sg;
          out.push_back(v);
          return;
        }
        const Row &g = groups[t];
        Row b;
        for (int i : g)
          b.push_back(a[i]);
        sort(b.begin(), b.end());
        do {
          bool ok = true;
          for (int i = 0; i < int(b.size()); i++) {
            if (src.x[g[i]] != target.x[b[i]]) {
              ok = false;
              break;
            }
            m[g[i]] = b[i];
          }
          if (ok)
            recur(recur, t + 1);
        } while (next_permutation(b.begin(), b.end()));
      };
      reorder(reorder, 0);
    };
    choose(choose, 0, 0);
    return out;
  }
};
vector<WedgePattern> patterns(const Shape &s) {
  vector<WedgePattern> out;
  vector<Row> groups(s.p);
  int mark = -1;
  auto last = [&](auto &&self, int i, int used, int marked, int high) -> void {
    if (i < s.h()) {
      int q = s.group(i);
      for (int j = 0; j < s.p; j++) {
        auto &g = groups[j];
        if (q == 2 ? (marked >> j & 1)
                   : (!(marked >> j & 1) || (high >> j & 1)))
          continue;
        if (s.x[g.back()] > s.x[i])
          continue;
        g.push_back(i);
        self(self, i + 1, used, marked | (1 << j),
             high | (q == 3 ? 1 << j : 0));
        g.pop_back();
      }
      return;
    }
    WedgePattern t;
    t.groups = groups;
    t.mark = mark;
    for (auto &g : groups)
      if (g[1] < s.n())
        t.pairs.emplace_back(g[0], g[1]);
    for (int i = 0; i < s.n(); i++)
      if (!(used >> i & 1))
        t.free.push_back(i);
    out.push_back(t);
  };
  auto first = [&](auto &&self, int t, int used) -> void {
    if (t == s.p) {
      last(last, s.n() + s.p, used, 0, 0);
      return;
    }
    for (int i = 0; i < s.n(); i++)
      if (!(used >> i & 1) && s.x[i] <= s.x[s.n() + t]) {
        if (i > 0 && s.x[i] == s.x[i - 1] && !(used >> (i - 1) & 1))
          continue;
        if (MARK && mark < 0) {
          mark = i;
          groups[t] = {i, s.n() + t};
          self(self, t + 1, used | (1 << i));
          mark = -1;
        }
        for (int j = i + 1; j < s.n(); j++)
          if (!(used >> j & 1) && s.x[j] <= s.x[s.n() + t]) {
            if (j > i + 1 && s.x[j] == s.x[j - 1] && !(used >> (j - 1) & 1))
              continue;
            groups[t] = {i, j, s.n() + t};
            self(self, t + 1, used | (1 << i) | (1 << j));
          }
      }
  };
  first(first, 0, 0);
  return out;
}
struct Descriptor {
  int pat;
  array<uint16_t, 7> masks{};
  array<Byte, 9> pairs{};
};
struct Move {
  array<uint16_t, 12> masks{};
  auto operator<=>(const Move &) const = default;
};
