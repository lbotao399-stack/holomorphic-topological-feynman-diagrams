#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;
constexpr int P = 1009;
inline int md(int64_t n) { return int((n % P + P) % P); }
int inv[P];
using V = array<int, 5>;
using Four = array<int, 4>;
using Mono = vector<int>;
using Mat = vector<Mono>;
using Fac = array<int, 256>;
mt19937 rng(4090193);
vector<Fac> trans;
auto start = chrono::steady_clock::now();
double timing() {
  return chrono::duration<double>(chrono::steady_clock::now() - start).count();
}
void init() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  Four a = {0, 1, 2, 3};
  do {
    Fac t = {};
    t[0] = 0;
    for (int mask = 1; mask < 256; mask++) {
      int b = 0, sg = 1;
      for (int i = 0; i < 8; i++)
        if (mask >> i & 1) {
          int j = a[i % 4] + 4 * (i / 4);
          if (__builtin_popcount(b >> j) % 2)
            sg = -sg;
          b |= 1 << j;
        }
      t[mask] = sg * b;
    }
    trans.push_back(t);
  } while (next_permutation(a.begin(), a.end()));
}
struct Sample {
  vector<Fac> val;
  Sample() {
    int x[8][5];
    for (int j = 0; j < 5; j++) {
      for (int i = 0; i < 8; i++)
        x[i][j] = int(rng() % P);
      x[3][j] = md(-x[0][j] - x[1][j] - x[2][j]);
    }
    Fac v = {};
    v[0] = 1;
    for (int mask = 1; mask < 256; mask++) {
      int j = __builtin_popcount(mask) - 1;
      if (j >= 5)
        continue;
      int z = 0, sg = 1;
      for (int i = 7; i >= 0; i--)
        if (mask >> i & 1) {
          z += sg * v[mask ^ (1 << i)] * x[i][j];
          sg = -sg;
        }
      v[mask] = md(z);
    }
    for (auto &t : trans) {
      Fac u = {};
      for (int mask = 1; mask < 256; mask++)
        u[mask] = t[mask] > 0 ? v[t[mask]] : -v[-t[mask]];
      val.push_back(u);
    }
  }
  int eval(const Mono &g) const {
    int a = 0;
    for (auto &t : val) {
      int z = 1;
      for (int m : g)
        z = z * t[m] % P;
      a += z;
    }
    return md(a);
  }
};
struct Eliminate {
  int rank = 0;
  Mat piv;
  explicit Eliminate(int n) : piv(n) {}
  bool add(Mono row) {
    int n = (int)piv.size();
    for (int j = 0; j < n; j++)
      if (row[j]) {
        int c = row[j];
        auto &p = piv[j];
        if (p.empty()) {
          c = inv[c];
          for (int i = j; i < n; i++)
            row[i] = row[i] * c % P;
          p = std::move(row);
          rank++;
          return true;
        }
        c = P - c;
        for (int i = j; i < n; i++)
          row[i] = (row[i] + c * p[i]) % P;
      }
    return false;
  }
};
using Poly = map<Mono, int>;
int resetmask(int &mask, int old_, int new_) {
  assert((mask >> old_ & 1) && !(mask >> new_ & 1));
  mask ^= (1 << old_) | (1 << new_);
  int n = __builtin_popcount(mask &
                             ((1 << max(old_, new_)) - (2 << min(old_, new_))));
  return n % 2 ? -1 : 1;
}
Poly anti(const Mono &g) {
  vector<pair<Mono, int>> terms = {{g, 1}};
  for (int i = 0; i < 4; i++) {
    int j = 0;
    while (!(g[j] >> (i + 4) & 1))
      j++;
    if (g[j] >> i & 1)
      continue;
    int k = 0;
    while (k < int(g.size()) && !(g[k] >> i & 1))
      k++;
    if (k == int(g.size()))
      return {};
    int n = terms.size();
    for (int t = 0; t < n; t++) {
      auto [a, c] = terms[t];
      c *= -resetmask(a[j], i + 4, i);
      c *= resetmask(a[k], i, i + 4);
      terms.emplace_back(std::move(a), c);
    }
  }
  Poly out;
  for (auto &[a, c] : terms) {
    sort(a.begin(), a.end());
    out[a] += c;
  }
  return out;
}
struct Shape {
  V w;
  int m;
  Mono sizes;
  Shape(V W, int M) : w(W), m(M) {
    for (int j = 0; j < w[0]; j++) {
      int b = 0;
      for (auto i : w)
        b += (i > j);
      sizes.push_back(b);
    }
  }
  Mono candidate(bool dual = false) {
    Mono left = sizes, g(left.size());
    int n = dual ? 3 : 4;
    for (int i = 0; i < 4; i++) {
      int s = 0;
      int ti = 0;
      for (int j = 0; j < int(left.size()); j++) {
        if (left[j] <= !dual)
          continue;
        if (left[j] > n) {
          s = 1;
          ti = j;
          break;
        }
        if (rng() % ++s == 0)
          ti = j;
      }
      if (!s)
        return {};
      g[ti] |= 16 << i;
      left[ti]--;
      if (!dual) {
        g[ti] |= 1 << i;
        left[ti]--;
      }
    }
    for (int j = 0; j < int(g.size()); j++) {
      Four p = {0, 1, 2, 3};
      shuffle(p.begin(), p.begin() + n, rng);
      for (int k = 0; k < n && left[j] > 0; k++)
        if (!(g[j] >> p[k] & 1)) {
          g[j] |= 1 << p[k];
          left[j]--;
        }
      if (left[j])
        return {};
    }
    sort(g.begin(), g.end());
    return g;
  }
  Mono varied() {
    Mono left = sizes, g(left.size());
    for (int i = 0; i < 4; i++) {
      int s = 0, ti = 0;
      for (int j = 0; j < int(left.size()); j++) {
        if (!left[j])
          continue;
        if (left[j] > 3 || (sizes[j] > 1 && rng() % 3 == 0)) {
          s = 1;
          ti = j;
          break;
        }
        if (rng() % ++s == 0)
          ti = j;
      }
      if (!s)
        return {};
      g[ti] |= 16 << i;
      left[ti]--;
    }
    for (int j = 0; j < int(g.size()); j++) {
      Four p = {0, 1, 2, 3};
      shuffle(p.begin(), p.end(), rng);
      for (int k = 0; k < 4 && left[j] > 0; k++) {
        g[j] |= 1 << p[k];
        left[j]--;
      }
      if (left[j])
        return {};
    }
    sort(g.begin(), g.end());
    return g;
  }
  Mat choose() {
    vector<Sample> s(m + 2);
    Eliminate a(m + 2);
    set<Mono> seen;
    Mat g;
    for (int j = 0; a.rank < m && j < 15000 + 400 * m; j++) {
      auto x = j < 50 + 5 * m ? candidate() : varied();
      if (x.empty() || !seen.insert(x).second)
        continue;
      auto terms = anti(x);
      if (terms.empty())
        continue;
      Mono r;
      for (auto &p : s) {
        int t = 0;
        for (auto &[g, c] : terms)
          t += c * p.eval(g);
        r.push_back(md(t));
      }
      if (a.add(r))
        g.push_back(x);
    }
    return g;
  }
};
vector<Shape> read(int h) {
  ifstream f("t" + to_string(h));
  V w;
  int m;
  vector<Shape> S;
  while (f >> w[0] >> w[1] >> w[2] >> w[3] >> w[4] >> m)
    S.emplace_back(w, m);
  return S;
}
ostream &operator<<(ostream &os, const V &v) {
  for (auto a : v)
    os << a << " ";
  return os;
}
