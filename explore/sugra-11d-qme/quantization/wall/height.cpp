// C++17. Cubic shear on the traceless (5,5) in slot dimension five.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;
constexpr int p = 1009, n = 306;
using V = array<int, 2>;
using W = array<V, 5>;
using U = array<int, 5>;

int mod(int z) {
  z %= p;
  return z < 0 ? z + p : z;
}

int sample() {
  static uint64_t state = 183;
  state = state * 48271 % 2147483647;
  return state % p;
}

W plane() {
  int b = sample(), c = sample(), d = sample();
  W w{{V{1 - b * b, -b * c - d}, V{-b * c + d, 1 - c * c},
       V{1 + b * b, b * c + d}, V{b * c - d, 1 + c * c}, V{2 * b, 2 * c}}};
  for (auto &row : w)
    for (auto &entry : row)
      entry = mod(entry);
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++) {
      int z = 0;
      for (int k = 0; k < 5; k++)
        z += (k == 2 || k == 3 ? -1 : 1) * w[k][i] * w[k][j];
      assert(!mod(z));
    }
  return w;
}

V times(const U &x, const W &w) {
  V y{};
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 2; j++)
      y[j] += x[i] * w[i][j];
  return {mod(y[0]), mod(y[1])};
}

int det(V x, V y) { return mod(x[0] * y[1] - x[1] * y[0]); }
int main() {
  array<W, n> planes;
  for (auto &w : planes)
    w = plane();
  array<array<int, n>, n> matrices;
  for (auto &row : matrices) {
    U a{}, b{};
    for (auto &z : a)
      z = sample();
    for (auto &z : b)
      z = sample();
    for (int j = 0; j < n; j++) {
      const auto &w = planes[j];
      V x = times(a, w), y = times(b, w);
      int t = det(x, y), u = 0;
      for (int k = 0; k < 5; k++) {
        int v = det(x, w[k]);
        u += (k + 1) * mod(mod(v * v) * v);
      }
      row[j] = mod(mod(t * t) * u);
    }
  }
  int r = 0;
  for (int j = 0; j < n; j++) {
    int i = r;
    while (i < n && !matrices[i][j])
      i++;
    if (i == n)
      continue;
    swap(matrices[i], matrices[r]);
    auto &row = matrices[r];
    for (int k = r + 1; k < n; k++) {
      int f = matrices[k][j];
      for (int l = j; l < n; l++)
        matrices[k][l] = mod(matrices[k][l] * row[j] - f * row[l]);
    }
    r++;
  }
  cout << "slots 5 shape (5,5) dimension " << 13 * 11 * 12 / 6 << " cubic rank "
       << r << endl;
  assert(r == 286);
}
