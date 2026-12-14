#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Z = long long;
constexpr Z p = 1000000009;
Z power(Z x, Z k = p - 2) {
  Z a = 1;
  for (; k; k >>= 1, x = x * x % p)
    if (k & 1)
      a = a * x % p;
  return a;
}
template <int n, int m> Z triangular(Z (&A)[n][m]) {
  Z d = 1;
  for (int k = 0; k < n; ++k) {
    int i = k;
    while (i < n && !A[i][k])
      ++i;
    if (i == n)
      return 0;
    if (i > k) {
      for (int j = k; j < m; ++j)
        swap(A[i][j], A[k][j]);
      d = -d;
    }
    d = d * A[k][k] % p;
    Z c = power(A[k][k]);
    for (int j = k + 1; j < m; ++j)
      A[k][j] = A[k][j] * c % p;
    for (i = k + 1; i < n; ++i)
      if (A[i][k]) {
        Z t = A[i][k];
        for (int j = k + 1; j < m; ++j)
          A[i][j] = (A[i][j] - t * A[k][j]) % p;
      }
  }
  return (d + p) % p;
}
using Point = array<Z, 16>;
int a[16], b[16], pos[16];
Z C[5][16];
Z value(const Point &t) {
  Z L[11][14] = {}, powers[16], times = 1;
  for (int e = 0; e < 16; ++e) {
    times = times * t[e] % p;
    powers[e] = times;
  }
  assert(times);
  Z inv = power(times);
  for (int e = 15; e >= 0; --e) {
    Z c = inv * (e ? powers[e - 1] : 1) % p;
    inv = inv * t[e] % p;
    powers[e] = c;
    int i = a[e], j = b[e];
    if (i < 11)
      L[i][i] += c;
    if (j < 11)
      L[j][j] += c;
    if (i < 11 && j < 11) {
      L[i][j] -= c;
      L[j][i] -= c;
    }
  }
  for (int i = 0; i < 11; ++i)
    for (int j = 0; j < 11; ++j)
      L[i][j] %= p;
  for (int i = 0; i < 3; ++i)
    L[i + 8][11 + i] = 1;
  Z U = times * triangular(L) % p;
  assert(U);
  Z V[12][3] = {};
  for (int i = 10; i >= 0; --i)
    for (int c = 0; c < 3; ++c) {
      Z r = L[i][11 + c];
      for (int j = i + 1; j < 11; ++j)
        r = (r - L[i][j] * V[j][c]) % p;
      V[i][c] = r;
    }
  Z M[15][15];
  for (int e = 1; e < 16; ++e)
    for (int c = 0; c < 3; ++c) {
      Z y = (V[a[e]][c] - V[b[e]][c]) * powers[e] % p;
      for (int i = 0; i < 5; ++i)
        M[5 * c + i][e - 1] = C[i][e] * y;
    }
  return triangular(M) * power(U, 5) % p * powers[0] % p;
}
struct Trial {
  Point t;
  Z weight;
};
int main() {
  int count;
  cin >> count;
  for (int g = 0; g < count; ++g) {
    int tasks, k;
    cin >> tasks >> k;
    for (int e = 0; e < 16; ++e)
      cin >> a[e] >> b[e] >> pos[e];
    for (auto &row : C)
      for (auto &x : row)
        cin >> x;
    vector<Trial> shares(k);
    for (auto &q : shares) {
      cin >> q.weight;
      for (auto &v : q.t)
        cin >> v;
    }
    while (tasks--) {
      Z T[12], B[12];
      for (auto &v : T)
        cin >> v;
      for (auto &v : B)
        cin >> v;
      for (int z = 5; z <= 29; ++z) {
        Z ans = 0;
        for (auto &q : shares) {
          Point t;
          for (int e = 0; e < 16; ++e)
            t[e] = q.t[e] * ((T[pos[e]] + z * B[pos[e]]) % p) % p;
          ans = (ans + q.weight * value(t)) % p;
        }
        cout << (ans + p) % p << ' ';
      }
      cout << '\n';
    }
    assert(cin);
  }
}
