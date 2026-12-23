// Highest polynomial tests for the degree-five differential at excess one and
// two.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <set>
#include <vector>
using namespace std;
#ifndef PRIME
#define PRIME 1009
#endif
constexpr int P = PRIME;
int md(int64_t a) { return int((a % P + P) % P); }
using Vec = array<int, 5>;
using Six = array<int, 6>;
using Polynomial = vector<int>;
mt19937 rng(18491);
int inv[P];
struct Sample {
  Vec q[6], u[6];
  Sample() {
    for (int i = 0; i < 6; i++) {
      q[i][0] = 1;
      int sum = 0;
      for (int j = 1; j < 5; j++) {
        q[i][j] = int(rng() % 9) - 4;
        u[i][j] = int(rng() % 9) - 4;
        sum += u[i][j] * q[i][j];
      }
      u[i][0] = -sum;
    }
  }
};
int dot(Vec p, Vec u) {
  int v = 0;
  for (int i = 0; i < 5; i++)
    v += p[i] * u[i];
  return v;
}
// External determinants and contractions. Six slots and five coordinates.
using Factors = array<int, 164>;
void minors(int *a, Vec *p, bool reverse, int n) {
  a[0] = 1;
  for (int mask = 1; mask < (1 << n); mask++) {
    int v = __builtin_popcount(mask) - 1;
    if (v == 5)
      continue;
    if (reverse)
      v = 4 - v;
    int sum = 0, s = 1;
    for (int j = n - 1; j >= 0; j--)
      if (mask >> j & 1) {
        sum += s * a[mask ^ (1 << j)] * p[j][v];
        s = -s;
      }
    a[mask] = sum;
  }
}
void factors(Factors &f, Vec *p, Vec *u, int n) {
  minors(f.data(), p, false, n);
  minors(f.data() + 64, u, true, n);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      if (i != j)
        f[128 + 6 * i + j] = dot(p[j], u[i]);
}
int sign(Six perm) {
  int sg = 1;
  for (int i = 0; i < 6; i++)
    for (int j = i + 1; j < 6; j++)
      if (perm[i] > perm[j])
        sg = -sg;
  return sg;
}
// h distinguishes the three possible five-slot jet orders.
Six orders(int h) {
  if (h == 3)
    return {2, 2, 2, 2, 2, 2};
  if (h == 4)
    return {2, 2, 2, 2, 2, 3};
  return {2, 2, 2, 2 + (h == 2), 3 + (h == 1), 0};
}
int slots(int h) { return h < 3 ? 5 : 6; }
Polynomial candidate(Vec w, int h) {
  int n = slots(h);
  Six m = orders(h), order = {0, 1, 2, 3, 4, 5};
  Polynomial g;
  shuffle(order.begin(), order.begin() + n, rng);
  int z = 0;
  for (int j = 0; j < -w[4]; j++) {
    int mask = 0;
    for (int x : w)
      if (x < -j)
        mask += 1 << order[z++];
    g.push_back(mask + 64);
  }
  for (int j = z; j < n; j++) {
    int i = order[j], r = rng() % (n - 1);
    r += r >= i;
    if (--m[r] < 0)
      return {};
    g.push_back(128 + 6 * i + r);
  }
  for (int j = 0; j < w[0]; j++) {
    int b = 0, mask = 0;
    for (int x : w)
      b += x > j;
    for (int i = 0; i < n; i++)
      if (m[i] == w[0] - j) {
        mask |= 1 << i;
        m[i]--;
        b--;
      }
    if (b < 0)
      return {};
    shuffle(order.begin(), order.begin() + n, rng);
    for (int t = 0; t < n; t++) {
      int i = order[t];
      if (b && m[i] > 0 && !(mask >> i & 1)) {
        mask |= 1 << i;
        m[i]--;
        b--;
      }
    }
    if (b)
      return {};
    g.push_back(mask);
  }
  for (int x : m)
    assert(!x);
  sort(g.begin(), g.end());
  return g;
}
struct Plain {
  vector<pair<int, Factors>> alt;
  Plain(const Sample &s, int h) {
    int n = slots(h);
    Six perm = {0, 1, 2, 3, 4, 5}, m = orders(h);
    do {
      Vec p[6], u[6];
      bool ok = true;
      for (int i = 0; i < n; i++) {
        if (m[i] != m[perm[i]]) {
          ok = false;
          break;
        }
        p[i] = s.q[perm[i]];
        u[i] = s.u[perm[i]];
      }
      if (!ok)
        continue;
      alt.emplace_back();
      alt.back().first = sign(perm);
      factors(alt.back().second, p, u, n);
    } while (next_permutation(perm.begin(), perm.begin() + n));
  }
  int eval(const Polynomial &g) const {
    int z = 0;
    for (auto &[a, f] : alt) {
      int y = a;
      for (int j : g)
        y = int64_t(y) * f[j] % P;
      z += y;
    }
    return md(z);
  }
};
struct Eliminate {
  int rank = 0;
  vector<vector<int>> piv;
  Eliminate(int n) : piv(n) {}
  bool add(vector<int> row) {
    int n = piv.size();
    for (int k = 0; k < n; k++)
      if (row[k]) {
        auto &p = piv[k];
        if (p.empty()) {
          int z = inv[row[k]];
          for (int j = k; j < n; j++)
            row[j] = row[j] * z % P;
          p = std::move(row);
          rank++;
          return true;
        }
        int a = P - row[k];
        for (int j = k; j < n; j++)
          row[j] = (row[j] + p[j] * a) % P;
      }
    return false;
  }
};
struct Basis {
  vector<pair<int, Polynomial>> source;
  vector<Sample> tests;
  Basis(Vec w, int e, int n, int dim) {
    vector<Sample> s(dim + 5);
    vector<Plain> tab[5];
    int first = n == 5 ? (e == 6 ? 0 : 1) : (e == 6 ? 3 : 4),
        last = (first == 1 ? 2 : first);
    for (int h = first; h <= last; h++)
      for (auto &u : s)
        tab[h].emplace_back(u, h);
    Eliminate piv(s.size());
    set<Polynomial> seen;
    for (int it = 0; piv.rank < dim; it++) {
      assert(it < 1000000);
      int h = first + rng() % (last - first + 1);
      auto g = candidate(w, h);
      if (g.empty() || !seen.insert(g).second)
        continue;
      vector<int> row(s.size());
      for (size_t j = 0; j < s.size(); j++) {
        row[j] = tab[h][j].eval(g);
      }
      if (piv.add(row))
        source.emplace_back(h, g);
    }
    for (size_t j = 0; j < s.size(); j++)
      if (!piv.piv[j].empty())
        tests.push_back(s[j]);
    assert(int(tests.size()) == dim);
  }
};
using Integer = __int128;
struct Merge {
  int sign, k, need;
  Factors a{}, b{};
  Integer eval(const Polynomial &g) const {
    Integer coeff[4] = {sign, 0, 0, 0};
    for (int j : g) {
      bool hit =
          j < 128 ? ((j >> k) & 1) : ((j - 128) / 6 == k || (j - 128) % 6 == k);
      for (int r = need; r > 0; r--)
        coeff[r] = a[j] * coeff[r] + (hit ? b[j] * coeff[r - 1] : 0);
      coeff[0] *= a[j];
    }
    return coeff[need];
  }
};
struct Bracket {
  vector<Merge> term[3];
  Bracket(const Sample &s, int e) {
    Six perm = {0, 1, 2, 3, 4, 5};
    do {
      int x = perm[0], y = perm[1];
      if (x > y)
        continue;
      for (int k = 3; k <= 4; k++) {
        if (e == 6 && k != 4)
          continue;
        if (e == 7 && k == 3 && y == 5)
          continue;
        if (e == 7 && y != 5 && perm[5] != 5)
          continue;
        Vec p[5], v[5];
        for (int j = 0, t = 2; j < 5; j++)
          if (j != k) {
            p[j] = s.q[perm[t]];
            v[j] = s.u[perm[t++]];
          }
        int h = e == 6 ? 0 : (y == 5 ? 1 : 2);
        auto &a = term[h].emplace_back();
        a.k = k;
        a.sign = k % 2 ? -sign(perm) : sign(perm);
        a.need = 2 + (e == 7 && y == 5);
        for (int side = 0; side < 2; side++) {
          int r = side ? y : x;
          p[k] = s.q[r];
          int c = side ? dot(s.q[y], s.u[x]) : -dot(s.q[x], s.u[y]);
          for (int l = 0; l < 5; l++)
            v[k][l] = c * s.u[r][l];
          factors(side ? a.b : a.a, p, v, 5);
        }
      }
    } while (next_permutation(perm.begin(), perm.end()));
  }
  int64_t eval(int h, const Polynomial &g) const {
    Integer x = 0;
    for (auto &t : term[h])
      x += t.eval(g);
    assert(x == int64_t(x));
    return int64_t(x);
  }
};
int lower(Vec w, int e, int goal) {
  if (!goal)
    return 0;
  int n = goal + 5;
  static int prev = 0;
  static vector<Bracket> tab;
  if (e != prev) {
    tab.clear();
    prev = e;
  }
  while (int(tab.size()) < n)
    tab.emplace_back(Sample{}, e);
  Eliminate piv(n);
  set<Polynomial> seen;
  for (int tries = 0; piv.rank < goal; tries++) {
    assert(tries < 200000);
    int h = e == 6 ? 0 : (1 + rng() % 2);
    auto g = candidate(w, h);
    if (g.empty() || !seen.insert(g).second)
      continue;
    vector<int> row(n);
    for (int r = 0; r < n; r++) {
      row[r] = md(tab[r].eval(h, g));
    }
    piv.add(row);
  }
  return piv.rank;
}
int main() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  Vec w;
  int goal, a, b;
  while (cin >> w[0] >> w[1] >> w[2] >> w[3] >> w[4] >> goal >> a >> b) {
    int e = 0;
    for (int x : w)
      e += x;
    assert(e == 6 || e == 7);
    if (!a) {
      cout << lower(w, e, goal) << endl;
      continue;
    }
    Basis src(w, e, 5, a), dst(w, e, 6, b);
    for (auto &s : dst.tests) {
      Bracket D(s, e);
      for (auto &[h, g] : src.source)
        cout << D.eval(h, g) << " ";
      cout << endl;
    }
  }
}
