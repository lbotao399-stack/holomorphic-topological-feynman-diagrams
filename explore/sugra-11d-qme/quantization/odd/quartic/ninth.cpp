#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <vector>
using namespace std;
constexpr int P = 1009;
int mod(int64_t x) { return (x % P + P) % P; }
int power(int x, int b) {
  int r = 1;
  while (b--) {
    r = r * x % P;
  }
  return r;
}
using V = array<int, 5>;
using S = array<int, 6>;
using T = array<int, 7>;
using G = array<int, 13>;
mt19937 rng(31337027);
auto first = chrono::steady_clock::now();
double timing() {
  return chrono::duration<double>(chrono::steady_clock::now() - first).count();
}
int dot(const V &p, const V &v) {
  int d = 0;
  for (int i = 0; i < 5; i++)
    d += p[i] * v[i];
  return d % P;
}
struct Sample {
  V x[7], u[7];
  Sample() {
    for (int i = 0; i < 7; i++) {
      x[i][0] = 1;
      u[i][0] = 0;
      for (int j = 1; j < 5; j++) {
        x[i][j] = rng() % P;
        u[i][j] = rng() % P;
      }
      u[i][0] = mod(-dot(x[i], u[i]));
    }
  }
};
struct Factors {
  uint16_t value[72]{};
  void build(const V *x, const V *u, int sig, int fused) {
    int minor[64];
    minor[0] = sig;
    for (int k = 1; k < 63; k++) {
      int j = __builtin_popcount(k) - 1;
      int a = 0, b = 1;
      for (int i = 5; i >= 0; i--)
        if (k >> i & 1) {
          a += b * minor[k ^ (1 << i)] * x[i][j];
          b = -b;
        }
      minor[k] = mod(a);
    }
    for (int i = 0; i < 6; i++) {
      for (int j = 0; j < 6; j++)
        value[i * 6 + j] = dot(x[j], u[i]);
      value[36 + 6 * i] = minor[63 ^ (1 << i)];
      for (int m = 1; m <= 5; m++)
        value[36 + 6 * i + m] = value[36 + 6 * i + m - 1] * x[fused][0] % P;
    }
  }
  int eval(const G &g, int f) const {
    const auto *a = value;
    uint64_t x =
        uint64_t(a[g[0]]) * a[g[1]] * a[g[2]] * a[g[3]] * a[g[4]] * a[g[5]];
    return int(x % P) * a[g[6 + f]];
  }
};
struct Rank {
  vector<vector<int>> p;
  int r = 0;
  explicit Rank(int n) : p(n) {}
  bool add(vector<int> v) {
    for (int k = 0; k < int(p.size()); k++)
      if (v[k]) {
        auto &b = p[k];
        if (b.empty()) {
          int t = power(v[k], P - 2);
          for (int j = k; j < int(p.size()); j++)
            v[j] = v[j] * t % P;
          b = std::move(v);
          r++;
          return true;
        }
        int t = P - v[k];
        for (int j = k; j < int(p.size()); j++)
          v[j] = (v[j] + b[j] * t) % P;
      }
    return false;
  }
};
template <size_t N> int sign(const array<int, N> &p) {
  int a = 1;
  for (int i = 0; i < int(N); i++)
    for (int j = i + 1; j < int(N); j++)
      if (p[i] > p[j])
        a = -a;
  return a;
}
S profile[3] = {{2, 2, 2, 2, 2, 5}, {2, 2, 2, 2, 3, 4}, {2, 2, 2, 3, 3, 3}};
int ns[3] = {79, 580, 483};
struct Basis {
  int h;
  vector<G> v;
  explicit Basis(int k) : h(k) {
    int n = ns[h] + 4;
    S p = {0, 1, 2, 3, 4, 5}, m = profile[h];
    vector<S> orders;
    do {
      bool ok = true;
      for (int i = 0; i < 6; i++)
        if (m[i] != m[p[i]])
          ok = false;
      if (ok)
        orders.push_back(p);
    } while (next_permutation(p.begin(), p.end()));
    vector<vector<Factors>> tests(n);
    for (auto &s : tests) {
      Sample a;
      for (auto &perm : orders) {
        V x[6], u[6];
        for (int i = 0; i < 6; i++) {
          x[i] = a.x[perm[i]];
          u[i] = a.u[perm[i]];
        }
        s.emplace_back();
        s.back().build(x, u, mod(sign(perm)), 0);
      }
    }
    Rank R(n);
    set<G> seen;
    for (int it = 0; it < 5000000 && R.r < ns[h]; it++) {
      S g{}, deg = m;
      int omit = rng() % 6;
      for (int i = 0; i < 6; i++)
        deg[i] -= i != omit;
      bool bad = false;
      for (int i = 0; i < 6; i++) {
        int j = rng() % 5;
        j += j >= i;
        if (--deg[j] < 0)
          bad = true;
        g[i] = j;
      }
      if (bad)
        continue;
      G red;
      red.fill(500);
      for (auto &q : orders) {
        G z{};
        for (int i = 0; i < 6; i++) {
          z[q[i]] = 6 * q[i] + q[g[i]];
          z[6 + q[i]] = 36 + 6 * q[omit] + deg[i];
        }
        red = min(red, z);
      }
      if (!seen.insert(red).second)
        continue;
      vector<int> w(n);
      for (int i = 0; i < n; i++) {
        long long x = 0;
        for (auto &f : tests[i])
          x += f.eval(red, 0);
        w[i] = x % P;
      }
      if (R.add(std::move(w)))
        v.push_back(red);
    }
    cerr << "basis " << h << " " << v.size() << " " << timing() << endl;
    assert(int(v.size()) == ns[h]);
  }
};
struct Merge {
  int k, x, y, sg;
  T p;
};
vector<Merge> merged[2][3];
void moves() {
  for (int out = 0; out < 2; out++) {
    T r = out ? T{2, 2, 2, 2, 2, 2, 4} : T{2, 2, 2, 2, 2, 3, 3};
    T p = {0, 1, 2, 3, 4, 5, 6};
    do {
      int x = p[0], y = p[1];
      if (x >= y)
        continue;
      for (int h = 0; h < 3; h++)
        for (int k = 0; k < 6; k++) {
          if (profile[h][k] != r[x] + r[y] - 1)
            continue;
          bool ok = true;
          int a = 2;
          for (int i = 0; i < 6; i++)
            if (i != k && profile[h][i] != r[p[a++]])
              ok = false;
          if (ok)
            merged[out][h].push_back({k, x, y, (k % 2 ? -1 : 1) * sign(p), p});
        }
    } while (next_permutation(p.begin(), p.end()));
  }
}
vector<pair<int, int>> weights[7][7];
void roots() {
  for (int x : {2, 3})
    for (int y : {2, 3, 4}) {
      int ord = y == 2 ? 3 : y == 3 ? 4 : 6;
      int r = 1;
      for (;; r++) {
        bool ok = true;
        int t = 1;
        for (int j = 1; j < ord; j++) {
          t = t * r % P;
          if (t == 1)
            ok = false;
        }
        if (ok && t * r % P == 1)
          break;
      }
      for (int i = 0, u = 1; i < ord; i++, u = u * r % P)
        weights[x][y].push_back({u, power(u, ord - y) * power(ord, P - 2) % P});
    }
}
void append(const Sample &s, const Basis &B, int out, vector<int> &row) {
  int h = B.h;
  vector<uint64_t> z(B.v.size());
  T r = out ? T{2, 2, 2, 2, 2, 2, 4} : T{2, 2, 2, 2, 2, 3, 3};
  for (auto &[k, x, y, sg, p] : merged[out][h]) {
    V q[6], u[6];
    int j = 2;
    for (int i = 0; i < 6; i++)
      if (i != k) {
        q[i] = s.x[p[j]];
        u[i] = s.u[p[j++]];
      }
    int a = dot(s.x[y], s.u[x]), b = dot(s.x[x], s.u[y]);
    for (auto [t, c] : weights[r[x]][r[y]]) {
      for (int i = 0; i < 5; i++) {
        q[k][i] = mod(s.x[x][i] + t * s.x[y][i]);
        u[k][i] = mod(-b * s.u[x][i] + t * a * s.u[y][i]);
      }
      assert(dot(q[k], u[k]) == 0);
      Factors f;
      f.build(q, u, mod(c * sg), k);
      for (int l = 0; l < int(B.v.size()); l++)
        z[l] += f.eval(B.v[l], k);
    }
  }
  for (auto a : z)
    row.push_back(a % P);
}
int main() {
  moves();
  roots();
  vector<Basis> B;
  for (int h = 0; h < 3; h++)
    B.emplace_back(h);
  Rank A(1142);
  for (int n = 0; n < 1600 && A.r < 907; n++) {
    Sample s;
    vector<int> row;
    for (auto &b : B)
      append(s, b, n >= 935, row);
    A.add(std::move(row));
    if (n % 100 == 0)
      cerr << n << " " << A.r << " " << timing() << endl;
  }
  cout << A.r << endl;
}
