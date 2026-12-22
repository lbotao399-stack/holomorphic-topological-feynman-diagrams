// Cubic coupling to harmonic sixth powers in ten slots. C++17.
#ifdef __ARM_FEATURE_DOTPROD
#include <arm_neon.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using namespace std;

constexpr int P = 127;
int inv[P];
int mod(int x) {
  x %= P;
  return x < 0 ? x + P : x;
}
// Matrix product with integral entries, reduced modulo 127 only after each
// panel. A dot product contains at most 64 products of integers <= 127.
using Cell = uint32_t;
void multiply(int m, int n, int k, const Cell *a, int da, const Cell *b, int db,
              Cell *c, int dc, bool add) {
  assert(k <= 64);
  int row = 0;
#ifdef __ARM_FEATURE_DOTPROD
  constexpr int B = 4;
  const int block = 4 * B, pad = (k + 15) / 16 * 16;
  vector<uint8_t> left(m * pad), right(pad * block);
  for (int i = 0; i < m; i++)
    for (int t = 0; t < k; t++)
      left[i * pad + t] = a[i * da + t];
  for (; row + block <= n; row += block) {
    for (int t = 0; t < k; t++)
      for (int x = 0; x < block; x++)
        right[(t / 4) * block * 4 + x * 4 + t % 4] = b[t * db + row + x];
    int i = 0;
    for (; i + 4 <= m; i += 4) {
      uint32x4_t out[4][B];
      for (int u = 0; u < 4; u++)
        for (int x = 0; x < B; x++)
          out[u][x] =
              add ? vld1q_u32(c + (i + u) * dc + row + 4 * x) : vdupq_n_u32(0);
      for (int t = 0; t < k; t += 16) {
        uint8x16_t inputs[4];
        for (int u = 0; u < 4; u++)
          inputs[u] = vld1q_u8(left.data() + (i + u) * pad + t);
        for (int x = 0; x < B; x++) {
#define UPDATE_LANE(j)                                                         \
  {                                                                            \
    auto v = vld1q_u8(right.data() + t * block + 16 * (j * B + x));            \
    for (int u = 0; u < 4; u++)                                                \
      out[u][x] = vdotq_laneq_u32(out[u][x], v, inputs[u], j);                 \
  }
          UPDATE_LANE(0)
          UPDATE_LANE(1)
          UPDATE_LANE(2)
          UPDATE_LANE(3)
#undef UPDATE_LANE
        }
      }
      for (int u = 0; u < 4; u++)
        for (int x = 0; x < B; x++)
          vst1q_u32(c + (i + u) * dc + row + 4 * x, out[u][x]);
    }
    for (; i < m; i++)
      for (int x = 0; x < block; x++) {
        Cell v = add ? c[i * dc + row + x] : 0;
        for (int t = 0; t < k; t++)
          v += a[i * da + t] * b[t * db + row + x];
        c[i * dc + row + x] = v;
      }
  }
#endif
  for (int i = 0; i < m; i++)
    for (int j = row; j < n; j++) {
      Cell v = add ? c[i * dc + j] : 0;
      for (int t = 0; t < k; t++)
        v += a[i * da + t] * b[t * db + j];
      c[i * dc + j] = v;
    }
}

int snap(Cell x) { return x % P; }
int ge(Cell *mat, int nr, int nc) {
  int rank = 0;
  constexpr int BW = 64;
  vector<Cell> C(nr * BW), Tmp(BW * nc), T(BW * BW);
  auto M = [&](int i) { return mat + size_t(i) * nc; };
  auto L = [&](int i) { return C.data() + i * BW; };
  for (int off = 0; off < nc && rank < nr; off += BW) {
    int end = min(nc, off + BW), start = rank, b = 0;
    for (int j = off; j < end && rank < nr; j++) {
      int i = rank;
      while (i < nr && !snap(M(i)[j]))
        i++;
      if (i == nr)
        continue;
      if (i != rank) {
        swap_ranges(M(i) + off, M(i) + nc, M(rank) + off);
        swap_ranges(L(i), L(i) + b, L(rank));
      }
      int f = inv[snap(M(rank)[j])];
      auto p = M(rank);
      for (int u = j; u < end; u++)
        p[u] = snap(f * snap(p[u]));
      L(rank)[b] = f;
      for (i = rank + 1; i < nr; i++) {
        auto v = M(i);
        Cell c = P - snap(v[j]);
        L(i)[b] = c;
        if (c != P)
          for (int u = j + 1; u < end; u++)
            v[u] += c * p[u];
      }
      ++rank;
      ++b;
    }
    if (!b || end == nc)
      continue;
    int n = nc - end;
    for (int i = 0; i < b; i++) {
      Cell *a = T.data() + i * BW;
      auto f = L(start + i);
      for (int j = 0; j < b; j++) {
        int x = int(i == j);
        for (int u = 0; u < i; u++)
          x += int(f[u]) * int(T[u * BW + j]);
        a[j] = x % P * int(f[i]) % P;
      }
    }
    multiply(b, n, b, T.data(), BW, M(start) + end, nc, Tmp.data(), nc, false);
    for (int i = 0; i < b; i++)
      for (int j = 0; j < n; j++)
        Tmp[i * nc + j] = snap(Tmp[i * nc + j]);
    if (nr > rank) {
      multiply(nr - rank, n, b, L(rank), BW, Tmp.data(), nc, M(rank) + end, nc,
               true);
      for (int i = rank; i < nr; i++)
        for (int j = end; j < nc; j++)
          M(i)[j] = snap(M(i)[j]);
    }
  }
  return rank;
}
using V = array<int, 10>;
mt19937 rng(20261222);
pair<V, V> plane() {
  int skew[5][5] = {};
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < i; j++)
      skew[i][j] = -(skew[j][i] = (int)(rng() % P));
  auto take = [&]() {
    V a{};
    int r[5];
    for (auto &x : r)
      x = rng() % P;
    for (int i = 0; i < 5; i++) {
      int t = 0;
      for (int j = 0; j < 5; j++)
        t += skew[i][j] * r[j];
      a[i] = mod(r[i] + t);
      a[5 + i] = mod(r[i] - t);
    }
    return a;
  };
  return {take(), take()};
}
int dot(V a, V b) {
  int v = 0;
  for (int i = 0; i < 5; i++)
    v += a[i] * b[i] - a[5 + i] * b[5 + i];
  return mod(v);
}
int eval(V u, V x, V y, bool triple) {
  int ux = dot(u, x), uy = dot(u, y);
  int z = 0;
  for (int i = 0; i < 10; i++) {
    int r = mod(ux * y[i] - uy * x[i]);
    int s = triple ? u[i] * u[i] : r * r;
    z += (i + 1) * u[i] * (s % P);
  }
  return mod((z % P) * (ux * ux * ux % P));
}
void test() {
  int n = 4290, m = n + 88;
  vector<V> u;
  for (int i = 0; i < m; i++)
    u.push_back(plane().first);
  vector<Cell> A(size_t(m) * m);
  for (int i = 0; i < m; i++) {
    auto [x, y] = plane();
    for (int j = 0; j < m; j++)
      A[size_t(i) * m + j] = eval(u[j], x, y, i > m - 60);
  }
  int r = ge(A.data(), m, m);
  assert(r == n);
  cout << "cubic couplings " << n << " " << r << " " << n - r << endl;
}
int main() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  test();
}
