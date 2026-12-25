// Numerical integer kernels for soft_distinct.py. See soft_distinct.md.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>

#include <iostream>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
using namespace std;
// Jets of soft_distinct.cpp with a node for two positions on one edge.
namespace jets {

using LL = int64_t;
using Wide = __int128;
constexpr int width = 81;
using Row = array<LL, width>;
// A node interpolates one length jointly with up to two positions on it.
struct Node {
  int edge, slots, slot[2], n, x[10], y[10][2];
  LL basis[10][10], divisor;
};
struct Term {
  int h[4], p[4], sign;
  int coeff[16][27][2];
};
int C[4][9], m[3], particular[9][9], Q[3][2];
int T[9], X[3];
Node nodes[8];
vector<Term> terms;
LL minor3(LL M[4][4], int i, int j) {
  int a = (i + 1) % 4, b = (i + 2) % 4, c = (i + 3) % 4;
  int x = (j + 1) % 4, y = (j + 2) % 4, z = (j + 3) % 4;
  // A cyclic permutation of three retained indices has positive sign.
  return M[a][x] * (M[b][y] * M[c][z] - M[b][z] * M[c][y]) -
         M[a][y] * (M[b][x] * M[c][z] - M[b][z] * M[c][x]) +
         M[a][z] * (M[b][x] * M[c][y] - M[b][y] * M[c][x]);
}
void compute(Row &res) {
  LL M[4][4] = {}, adj[4][4], U = 0, W[9][9] = {};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      for (int k = 0; k < 9; ++k)
        M[i][j] += T[k] * C[i][k] * C[j][k];
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      adj[i][j] = ((i + j) % 2 ? -1 : 1) * minor3(M, j, i);
      if (i == 0)
        U += M[j][i] * adj[i][j];
    }
  assert(U > 0 && U <= 6561);
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j) {
      for (int x = 0; x < 4; ++x)
        for (int y = 0; y < 4; ++y)
          W[i][j] += C[x][i] * C[y][j] * adj[x][y];
      assert(abs(W[i][j]) <= 2187);
    }
  LL L[9][9], value[9][2];
  for (int g = 0; g < 9; ++g)
    for (int k = 0; k < 9; ++k) {
      L[g][k] = U * particular[g][k];
      for (int j = 0; j < 9; ++j)
        L[g][k] -= W[k][j] * T[j] * particular[g][j];
    }
  for (int k = 0; k < 9; ++k) {
    for (int i = 0; i < 2; ++i) {
      value[k][i] =
          L[m[i]][k] - L[m[2]][k] - W[k][m[i]] * X[i] + W[k][m[2]] * X[2];
      assert(abs(value[k][i]) <= U);
    }
    for (int g = 0; g < 9; ++g) {
      L[g][k] += X[0] * W[k][m[0]];
      assert(abs(L[g][k]) <= U && abs(L[g][k] - T[g] * W[k][g]) <= U);
    }
  }
  Wide sums[width] = {};
  for (const auto &z : terms) {
    auto [i, j, k, h] = z.p;
    LL pf =
        z.sign * (W[i][j] * W[k][h] + W[i][k] * W[j][h] + W[i][h] * W[j][k]);
    if (!pf)
      continue;
    for (int mask = 0; mask < 16; ++mask) {
      int bit[4];
      LL w[4], diff[4];
      for (int t = 0; t < 4; ++t) {
        bit[t] = (mask >> t) & 1;
        w[t] = value[z.h[t]][bit[t]];
      }
      LL a = w[0] * w[1], b = w[2] * w[3], val = a * b;
      diff[0] = w[1] * b;
      diff[1] = w[0] * b;
      diff[2] = a * w[3];
      diff[3] = a * w[2];
      Wide base = Wide(pf) * val;
      for (int g = 0; g < 9; ++g) {
        LL at0[2] = {}, at1[2] = {};
        for (int t = 0; t < 4; ++t) {
          int s = z.h[t];
          at0[bit[t]] += diff[t] * L[g][s];
          at1[bit[t]] += diff[t] * (L[g][s] - T[g] * W[s][g]);
        }
        for (int q = 0; q < 3; ++q) {
          int slot = g * 3 + q;
          auto [r, d] = z.coeff[mask][slot];
          if (!r && !d)
            continue;
          sums[3 * slot] += base * r;
          sums[3 * slot + 1] +=
              base * d + Wide(pf) * r * (Q[q][0] * at0[0] + Q[q][1] * at0[1]);
          sums[3 * slot + 2] +=
              base * d + Wide(pf) * r * (Q[q][0] * at1[0] + Q[q][1] * at1[1]);
        }
      }
    }
  }
  // The four vertical columns have already removed four powers of U.
  LL divisor = T[m[0]] * U * U * U;
  for (int k = 0; k < width; ++k) {
    assert(sums[k] % divisor == 0);
    auto x = sums[k] / divisor;
    assert(x > -(Wide(1) << 50) && x < (Wide(1) << 50));
    res[k] = LL(x);
  }
}
void interpolate() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  for (auto &row : C)
    for (auto &x : row)
      cin >> x;
  for (auto &x : m)
    cin >> x;
  for (auto &row : particular)
    for (auto &x : row)
      cin >> x;
  for (auto &row : Q)
    for (auto &x : row)
      cin >> x;
  int size = 1;
  fill(T, T + 9, 1);
  for (Node &r : nodes) {
    cin >> r.edge >> r.slots >> r.slot[0] >> r.slot[1] >> r.n >> r.divisor;
    assert(r.n == 3 || r.n == 6 || r.n == 10);
    assert(r.slots >= 0 && r.slots <= 2 && r.divisor > 0);
    size *= r.n;
    for (int i = 0; i < r.n; ++i) {
      cin >> r.x[i];
      for (int s = 0; s < r.slots; ++s)
        cin >> r.y[i][s];
    }
    for (int i = 0; i < r.n; ++i)
      for (int j = 0; j < r.n; ++j)
        cin >> r.basis[i][j];
  }
  assert(size > 0 && size <= 100000);
  int count;
  cin >> count;
  assert(count > 0 && count <= 70);
  terms.resize(count);
  for (auto &r : terms) {
    for (auto &x : r.h)
      cin >> x;
    for (auto &x : r.p)
      cin >> x;
    cin >> r.sign;
    for (auto &a : r.coeff)
      for (auto &b : a)
        for (int &x : b)
          cin >> x;
    assert(cin.good());
  }
  vector<Row> grid(size);
  // Values of 81 jets on a tensor-product interpolation grid.
  for (int w = 0; w < size; ++w) {
    int code = w;
    for (const auto &r : nodes) {
      int j = code % r.n;
      T[r.edge] = r.x[j];
      for (int s = 0; s < r.slots; ++s)
        X[r.slot[s]] = r.y[j][s];
      code /= r.n;
    }
    compute(grid[w]);
  }
  // Each local inverse is supplied multiplied by its divisor.
  int stride = 1;
  for (const auto &r : nodes) {
    for (int base = 0; base < size; base += r.n * stride)
      for (int t = 0; t < stride; ++t) {
        static Wide next[10][width];
        for (int i = 0; i < r.n; ++i)
          for (int k = 0; k < width; ++k)
            next[i][k] = 0;
        for (int i = 0; i < r.n; ++i)
          for (int j = 0; j < r.n; ++j) {
            LL c = r.basis[i][j];
            if (!c)
              continue;
            const Row &old = grid[base + t + j * stride];
            for (int k = 0; k < width; ++k)
              next[i][k] += Wide(c) * old[k];
          }
        for (int i = 0; i < r.n; ++i)
          for (int k = 0; k < width; ++k) {
            assert(next[i][k] % r.divisor == 0);
            Wide v = next[i][k] / r.divisor;
            assert(v > -(Wide(1) << 50) && v < (Wide(1) << 50));
            grid[base + t + i * stride][k] = LL(v);
          }
      }
    stride *= r.n;
  }
  for (int w = 0; w < size; ++w)
    if (any_of(grid[w].begin(), grid[w].end(), [](LL v) { return v != 0; })) {
      cout << w;
      for (LL v : grid[w])
        cout << ' ' << v;
      cout << '\n';
    }
}

} // namespace jets
int main(int argc, char **argv) {
  static_assert(std::endian::native == std::endian::little);
  assert(argc > 1 && string(argv[1]) == "jets");
  jets::interpolate();
}
