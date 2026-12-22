// Cubic shear and iterated cubic shear on six slots. C++17.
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
using V = array<int, 3>;
using U = array<int, 6>;
using W = array<V, 6>;
V cross(V x, V y) {
  return {mod(x[1] * y[2] - x[2] * y[1]), mod(x[2] * y[0] - x[0] * y[2]),
          mod(x[0] * y[1] - x[1] * y[0])};
}
int dot(V x, V y) { return (x[0] * y[0] + x[1] * y[1] + x[2] * y[2]) % P; }
V times(W const &w, U const &x) {
  V y{};
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 3; j++)
      y[j] += w[i][j] * x[i];
  for (int j = 0; j < 3; j++)
    y[j] %= P;
  return y;
}
mt19937 rng(20261222);
template <class T> T randv() {
  T z;
  for (auto &x : z)
    x = rng() % P;
  return z;
}
W plane(int sgn) {
  V a = randv<V>();
  V r[3] = {randv<V>(), randv<V>(), randv<V>()};
  W w;
  for (int i = 0; i < 3; i++) {
    auto e = cross(r[i], a);
    for (int j = 0; j < 3; j++) {
      w[j][i] = mod(r[i][j] + e[j]);
      w[j + 3][i] = mod(r[i][j] - e[j]);
    }
  }
  if (sgn)
    for (int i = 0; i < 3; i++)
      w[0][i] = mod(-w[0][i]);
  return w;
}
int dim(int x, int y, int z) {
  int p = (x + 2) * (x + 2), q = (y + 1) * (y + 1), r = z * z;
  return (z ? 2 : 1) * (p - q) * (q - r) * (p - r) / 12;
}

int cube(int t) { return (t * t % P) * t % P; }
int d3(int a, int b, int c, const W &w, V x, V y, V z) {
  auto xy = cross(x, y), yz = cross(y, z);
  int x0 = x[0], x2 = xy[2], x3 = dot(xy, z);
  int ns[6];
  for (int j = 0; j < 6; j++)
    ns[j] = dot(xy, w[j]);
  int total = 0;
  for (int i = 0; i < 6; i++) {
    int l = w[i][0], m = mod(w[i][0] * y[1] - w[i][1] * y[0]),
        n = dot(w[i], yz);
    auto h = cross(w[i], y);
    int f[4] = {1}, g[4] = {};
    for (int t = 0; t < a - 3; t++) {
      int a0 = t < a - b   ? x0
               : t < a - c ? x2
                           : x3,
          b0 = t < a - b   ? l
               : t < a - c ? m
                           : n;
      for (int j = min(t + 1, 3); j > 0; j--)
        f[j] = mod(a0 * f[j] + b0 * f[j - 1]);
      f[0] = mod(f[0] * a0);
    }
    for (int j = 0; j < 6; j++) {
      int r = ns[j], v = dot(h, w[j]);
      g[0] += (j + 1) * cube(r);
      g[1] += (j + 1) * mod(r * r * v);
      g[2] += (j + 1) * mod(r * v * v);
      g[3] += (j + 1) * cube(v);
    }
    total += (i + 1) *
             mod(f[0] * g[3] + 3 * f[1] * g[2] + 3 * f[2] * g[1] + f[3] * g[0]);
  }
  return mod(total);
}

int d1(int a, int b, int c, const W &w, V x, V y, V z, V h) {
  auto xy = cross(x, y), yz = cross(y, z), zx = cross(z, x);
  int xyz = dot(xy, z);
  V h3, h2;
  for (int k = 0; k < 3; k++) {
    h3[k] = (h[0] * yz[k] + h[1] * zx[k] + h[2] * xy[k]) % P;
    h2[k] = mod(h[0] * y[k] - h[1] * x[k]);
  }
  int ans = 0;
  for (int k = 0; k < 6; k++) {
    int l1 = w[k][0] * h[0] % P;
    int l2 = mod(w[k][0] * h2[1] - w[k][1] * h2[0]);
    int l3 = dot(w[k], h3);
    int f[4] = {1};
    for (int t = 0; t < a; t++) {
      int u = t < a - b ? x[0] : t < a - c ? xy[2] : xyz;
      int v = t < a - b ? l1 : t < a - c ? l2 : l3;
      for (int l = min(3, t + 1); l > 0; l--)
        f[l] = (u * f[l] + v * f[l - 1]) % P;
      f[0] = u * f[0] % P;
    }
    ans += (k + 1) * f[3];
  }
  return ans % P;
}
int test(int a, int b, int c, bool twice) {
  int n = dim(a, b, c);
  int m = n + 66;
  vector<W> planes;
  for (int j = 0; j < m; j++)
    planes.push_back(plane(j % 2));
  vector<Cell> A(size_t(m) * m);
  for (int i = 0; i < m; i++) {
    auto X = randv<U>(), Y = randv<U>(), Z = randv<U>();
    V h = randv<V>();
    for (int j = 0; j < m; j++) {
      W const &w = planes[j];
      auto x = times(w, X), y = times(w, Y), z = times(w, Z);

      A[size_t(i) * m + j] =
          twice ? d3(a, b, c, w, x, y, z) : d1(a, b, c, w, x, y, z, h);
    }
  }
  int r = ge(A.data(), m, m);
  assert(n == r);
  cout << (twice ? "double " : "single ");
  cout << a << " " << b << " " << c << "  " << n << " " << r << " " << n - r
       << endl;
  return n - r;
}
int main() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  test(5, 4, 3, false);
  test(5, 5, 2, false);
  test(5, 5, 4, true);
}
