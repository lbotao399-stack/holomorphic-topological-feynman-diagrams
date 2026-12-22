#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
constexpr int p = 1009;
int md(int q) { return (q % p + p) % p; }
using Vec = array<int, 5>;
using Frame = array<Vec, 4>;
// Endpoint value and first derivative at each end, then value at (1,1).
// Multiplication uses the first-jet product rule at each endpoint.
struct Poly {
  int a, da, b, db, c;
  Poly operator*(const Poly &v) const {
    return {a * v.a % p, (a * v.da + da * v.a) % p, b * v.b % p,
            (b * v.db + db * v.b) % p, c * v.c % p};
  }
  int cut() const { return (c - a - da - b - db) % p; }
};
Poly linear(int a, int b) { return {a, b, b, a, (a + b) % p}; }
Poly scalar(int x) { return {x, 0, x, 0, x}; }
int minor(const Frame &f, int mask, int desc) {
  if (!mask)
    return 1;
  int i = __builtin_popcount(mask) - 1;
  int j = desc ? 4 - i : i;
  int x = 0, sign = 1;
  for (int k = 3; k >= 0; k--)
    if (mask >> k & 1) {
      x += sign * f[k][j] * minor(f, mask ^ (1 << k), desc);
      sign = -sign;
    }
  return md(x);
}
mt19937 rng(794);
struct Test {
  int sign, k;
  Poly values[32];
};
vector<Test> sample(int n) {
  Frame P{}, X{};
  int M[4][4] = {};
  for (int i = 0; i <= n; ++i) {
    int v = 0;
    P[i][0] = rng() % p;
    for (int j = 1; j < 5; ++j) {
      P[i][j] = rng() % p;
      int u = rng() % p;
      X[i][j] = u * P[i][0] % p;
      v -= u * P[i][j];
    }
    X[i][0] = md(v);
  }
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; j <= n; ++j)
      for (int k = 0; k < 5; ++k)
        M[i][j] = (M[i][j] + X[i][k] * P[j][k]) % p;
    assert(!M[i][i]);
  }
  vector<Test> out;
  array<int, 4> perm = {0, 1, 2, 3};
  do {
    // Put the bracket into position k of the alternating input.
    int i = perm[0], j = perm[1];
    if (i > j)
      continue;
    int sgn = 1;
    for (int h = 0; h < n; ++h)
      for (int l = h + 1; l <= n; ++l)
        if (perm[h] > perm[l])
          sgn = -sgn;
    for (int k = 0; k < n; ++k) {
      Test T{};
      T.sign = k % 2 ? -sgn : sgn;
      T.k = k;
      Frame pa{}, pb{}, xa{}, xb{};
      for (int h = 0, d = 2; h < n; ++h) {
        if (h == k) {
          pa[h] = P[i];
          pb[h] = P[j];
          for (int b = 0; b < 5; ++b) {
            xa[h][b] = md(-M[j][i] * X[i][b]);
            xb[h][b] = M[i][j] * X[j][b] % p;
          }
        } else {
          pa[h] = pb[h] = P[perm[d]];
          xa[h] = xb[h] = X[perm[d]];
          d++;
        }
      }
      for (int mask = 1; mask < 1 << n; ++mask) {
        bool hit = mask >> k & 1;
        int a = minor(pa, mask, 0), b = minor(xa, mask, 1);
        T.values[mask] = hit ? linear(a, minor(pb, mask, 0)) : scalar(a);
        T.values[8 + mask] = hit ? linear(b, minor(xb, mask, 1)) : scalar(b);
      }
      for (int h = 0; h < n; ++h)
        for (int l = 0; l < n; ++l)
          if (h != l) {
            int a = 0, b = 0;
            for (int x = 0; x < 5; ++x) {
              a += xa[h][x] * pa[l][x];
              b += xb[h][x] * pb[l][x];
            }
            T.values[16 + 3 * h + l] =
                (h == k || l == k) ? linear(a % p, b % p) : scalar(a % p);
          }
      out.push_back(T);
    }
  } while (next_permutation(perm.begin(), perm.begin() + n + 1));
  return out;
}
struct Column {
  array<int, 3> m;
  vector<int> mask;
};
int inv[p];
int main() {
  for (int i = 1; i < p; ++i)
    for (int j = 1; j < p; ++j)
      if (i * j % p == 1)
        inv[i] = j;
  int n, d, goal;
  while (cin >> n >> d >> goal) {
    vector<Column> cols(d);
    for (auto &v : cols) {
      int r;
      for (int i = 0; i < n; ++i)
        cin >> v.m[i];
      cin >> r;
      v.mask.resize(r);
      for (auto &u : v.mask)
        cin >> u;
    }
    int rank = 0;
    vector<vector<int>> piv(d);
    for (int l = 0; l < goal + 8 && rank < goal && rank < d; ++l) {
      auto tests = sample(n);
      vector<int> row(d);
      for (auto &T : tests)
        for (int a = 0; a < d; ++a) {
          auto &C = cols[a];
          // The bracket has total momentum degree m+1 and both orders must be
          // >= 2.
          if (C.m[T.k] < 3)
            continue;
          Poly f = scalar(1);
          for (int h : C.mask)
            f = f * T.values[h];
          row[a] += T.sign * f.cut();
        }
      for (int &v : row)
        v = md(v);
      for (int a = 0; a < d; ++a)
        if (row[a]) {
          if (piv[a].empty()) {
            int y = inv[row[a]];
            for (int j = a; j < d; ++j)
              row[j] = row[j] * y % p;
            piv[a] = row;
            ++rank;
            break;
          }
          int q = p - row[a];
          for (int j = a; j < d; ++j)
            row[j] = (row[j] + q * piv[a][j]) % p;
        }
    }
    cout << n << " " << d << " " << rank << endl;
  }
}
