#include "mixed-panel.hpp"
#include <array>
#include <iostream>
#include <utility>

using namespace std;

// Independent column reduction, using no panel operations.
template <int p> vector<int> slow(vector<uint16_t> const &x, int m, int n) {
  vector<vector<int>> basis(m);
  vector<int> result;
  for (int j = 0; j < n; j++) {
    vector<int> v(m);
    for (int i = 0; i < m; i++)
      v[i] = x[i * n + j];
    for (int i = 0; i < m; i++) {
      if (!v[i])
        continue;
      if (basis[i].empty()) {
        int z = 1;
        while (z * v[i] % p != 1)
          z++;
        for (int k = i; k < m; k++)
          v[k] = v[k] * z % p;
        basis[i] = std::move(v);
        result.push_back(j);
        break;
      }
      int c = p - v[i];
      for (int k = i; k < m; k++)
        v[k] = (v[k] + c * basis[i][k]) % p;
    }
  }
  return result;
}

template <int p> void check() {
  uint64_t state = 12345;
  auto next = [&]() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return int((state >> 32) % p);
  };
  int tests = 0;
  for (auto [m, n] : vector<pair<int, int>>{{0, 192},
                                            {20, 0},
                                            {1, 1},
                                            {47, 34},
                                            {193, 192},
                                            {192, 193},
                                            {212, 435},
                                            {412, 195},
                                            {587, 618},
                                            {601, 603}}) {
    for (int mode = 0; mode < 5; mode++) {
      vector<uint16_t> x(m * n);
      for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
          int a = next();
          if (mode == 0)
            a = (i + j) % 3 ? p - 1 : 0;
          if (mode == 1 && ((i % 5 == 0) || (j % 7 == 0) || j < 19))
            a = 0;
          if (mode == 2 && ((i + j) % 17 || i % 9 == 0))
            a = 0;
          if (mode == 3 && j >= 192 && j < 384)
            a = 0;
          x[i * n + j] = a;
        }
      if (mode == 1 && m > 2)
        for (int j = 0; j < n; j++)
          x[(m - 1) * n + j] = (x[j] + x[n + j]) % p;
      auto expected = slow<p>(x, m, n);
      if (mixed_panel::pivots<p>(x, m, n) != expected)
        throw runtime_error("column pivots");
      tests++;
    }
  }
  cout << "prime " << p << " column profile tests " << tests << endl;
}
int main() {
  check<251>();
  check<1009>();
}
