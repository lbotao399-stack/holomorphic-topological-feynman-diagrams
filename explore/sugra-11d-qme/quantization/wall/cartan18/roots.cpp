// Reflection-even E8 polynomials with doubled Cartan roots.
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
constexpr int p = 1009;
using Root = array<int, 8>;
vector<Root> roots;
struct Triple {
  int i, j, k;
};
vector<Triple> chains;
int pairings[240][240];
int dot(const Root &x, const Root &y) {
  int n = 0;
  for (int i = 0; i < 8; ++i)
    n += x[i] * y[i];
  return n;
}
void init() {
  for (int i = 0; i < 8; ++i)
    for (int j = i + 1; j < 8; ++j)
      for (int a : {-2, 2})
        for (int b : {-2, 2}) {
          Root x{};
          x[i] = a;
          x[j] = b;
          roots.push_back(x);
        }
  for (int m = 0; m < 256; m++)
    if (!(__builtin_popcount(m) % 2)) {
      Root x{};
      for (int k = 0; k < 8; k++)
        x[k] = (m >> k & 1) ? -1 : 1;
      roots.push_back(x);
    }
  assert(roots.size() == 240);
  for (int i = 0; i < 240; i++)
    for (int j = 0; j < 240; j++) {
      int n = dot(roots[i], roots[j]);
      assert(n % 4 == 0);
      pairings[i][j] = n / 4;
    }
  for (int i = 0; i < 240; i++)
    for (int j = 0; j < 240; j++)
      if (pairings[i][j] == 1)
        for (int k = 0; k < 240; k++)
          if (pairings[i][k] == 1 && pairings[j][k] == 1)
            chains.push_back({i, j, k});
  assert(chains.size() == 362880);
}
int mul(int a, int b) { return a * b % p; }
int eval(int t, const array<Root, 3> &xyz) {
  int x[240][19], y[240], z[240];
  long long out = 0;
  for (int i = 0; i < 240; i++) {
    x[i][0] = 1;
    int a = dot(roots[i], xyz[0]) % p;
    for (int k = 1; k <= 18; k++)
      x[i][k] = mul(x[i][k - 1], a);
    y[i] = dot(roots[i], xyz[1]) % p;
    z[i] = dot(roots[i], xyz[2]) % p;
  }
  if (t == 0 || t == 14) {
    for (auto &row : x)
      out += row[t == 14 ? 14 : 18];
  } else if (t <= 6) {
    for (int i = 0; i < 240; i++)
      for (int j = 0; j < 240; j++) {
        int w = pairings[i][j];
        if (!w)
          continue;
        int c = (x[i][1] * y[j] - y[i] * x[j][1]) % p;
        int v = mul(x[i][7 - t], x[j][(t == 4 ? 7 : 11) - t]);
        for (int h = 0; h < t; h++)
          v = mul(v, c);
        out += w * v;
      }
  } else {
    assert(t == 7 || t == 8);
    int c[240][240], a[240][240];
    for (int i = 0; i < 240; i++)
      for (int j = 0; j < 240; j++)
        if (pairings[i][j] == 1) {
          int u = (x[i][1] * y[j] - y[i] * x[j][1]) % p;
          c[i][j] = u;
          a[i][j] = mul(mul(u, u), mul(u, x[j][1]));
        }
    for (auto [i, j, k] : chains) {
      int d = (c[i][j] * z[k] + c[j][k] * z[i] + c[k][i] * z[j]) % p;
      if (t == 7) {
        out += mul(d, d) * mul(a[i][j], x[k][5]);
      } else {
        int square = mul(d, d);
        out += mul(square, square) * mul(x[i][2], mul(x[j][1], x[k][1]));
      }
    }
  }
  return int(out % p);
}
int main() {
  init();
  int t;
  while (cin >> t) {
    array<Root, 3> xyz;
    for (auto &v : xyz)
      for (int &n : v) {
        cin >> n;
        assert(cin && n >= 0 && n < p);
      }
    int a = eval(t, xyz);
    for (auto &v : xyz)
      v[7] = -v[7];
    int b = eval(t, xyz);
    cout << ((a + b) * 505 % p + p) % p << '\n';
  }
}
