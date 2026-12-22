// C++17. Cubic shear tests and a pencil of seven vertical momenta.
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
vector<int> pivots;
int ge(Cell *mat, int nr, int nc) {
  int rank = 0;
  pivots.clear();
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
      pivots.push_back(j);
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
    for (int i = 0; i < b; i++)
      copy_n(Tmp.data() + i * nc, n, M(start + i) + end);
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
using U = array<int, 7>;
using W = array<V, 7>;
V cross(V x, V y) {
  return {mod(x[1] * y[2] - x[2] * y[1]), mod(x[2] * y[0] - x[0] * y[2]),
          mod(x[0] * y[1] - x[1] * y[0])};
}
int dot(V x, V y) { return (x[0] * y[0] + x[1] * y[1] + x[2] * y[2]) % P; }
V times(W const &w, U const &x) {
  V y{};
  for (int i = 0; i < 7; i++)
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

U omega;
array<U, 6> frame;
int inner(U a, U b) {
  int s = 0;
  for (int j = 0; j < 7; j++)
    s += a[j] * b[j] * omega[j];
  return mod(s);
}
void axpy(U &a, int q, U b) {
  for (int i = 0; i < 7; i++)
    a[i] = mod(a[i] + q * b[i]);
}
bool prepare() {
  U one{};
  one.fill(1);
  int norm = inner(one, one);
  if (!norm || find(omega.begin(), omega.end(), 0) != omega.end())
    return false;
  int den = norm;
  for (int k : omega)
    den = mod(-den * k);
  bool split = false;
  for (int i = 1; i < P; i++)
    if (mod(i * i) == den)
      split = true;
  if (!split)
    return false;
  for (int j = 0; j < 6; j++) {
    int sign = j < 3 ? 1 : -1;
    for (int t = 0;; t++) {
      assert(t < 1000);
      auto a = randv<U>();
      axpy(a, mod(-inner(a, one) * inv[norm]), one);
      for (int k = 0; k < j; k++)
        axpy(a, mod(-inner(a, frame[k]) * inv[inner(frame[k], frame[k])]),
             frame[k]);
      int z = inner(a, a), v = 0;
      for (int i = 1; i < P; i++)
        if (mod(i * i * z) == mod(sign))
          v = i;
      if (!v)
        continue;
      for (int i = 0; i < 7; i++)
        frame[j][i] = mod(v * a[i]);
      break;
    }
  }
  return true;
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

  for (int i = 0; i < 3; i++) {
    U v{};
    for (int j = 0; j < 6; j++)
      axpy(v, w[j][i], frame[j]);
    for (int j = 0; j < 7; j++)
      w[j][i] = v[j];
  }
  for (int i = 0; i < 3; i++) {
    int a = 0;
    for (int j = 0; j < 7; j++)
      a += omega[j] * w[j][i];
    assert(!mod(a));
    for (int k = 0; k < 3; k++) {
      int b = 0;
      for (int j = 0; j < 7; j++)
        b += omega[j] * w[j][i] * w[j][k];
      assert(!mod(b));
    }
  }
  return w;
}
int dim(int x, int y, int z) {
  int p = (x + 2) * (x + 2), q = (y + 1) * (y + 1), r = z * z;
  return (z ? 2 : 1) * (p - q) * (q - r) * (p - r) / 12;
}
constexpr int nr = 16;
array<array<U, 3>, nr> trial;
vector<Cell> test(int a, int b, int c, int degree = 3) {
  int n = dim(a, b, c);
  assert(n <= 10000);
  int m = n + 70;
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
      auto xy = cross(x, y), yz = cross(y, z), zx = cross(z, x);
      int xyz = dot(xy, z);
      V h3, h2;
      for (int k = 0; k < 3; k++) {
        h3[k] = (h[0] * yz[k] + h[1] * zx[k] + h[2] * xy[k]) % P;
        h2[k] = mod(h[0] * y[k] - h[1] * x[k]);
      }
      int ans = 0;
      for (int k = 0; k < 7; k++) {
        int l1 = w[k][0] * h[0] % P;
        int l2 = mod(w[k][0] * h2[1] - w[k][1] * h2[0]);
        int l3 = dot(w[k], h3);
        int f[7] = {1};
        int nfac = 0;
        auto apply = [&](int u, int v, int d) {
          for (int t = 0; t < d; t++) {
            nfac++;
            for (int l = min(degree, nfac); l > 0; l--)
              f[l] = (u * f[l] + v * f[l - 1]) % P;
            f[0] = u * f[0] % P;
          }
        };
        apply(x[0], l1, a - b);
        apply(xy[2], l2, b - c);
        apply(xyz, l3, c);
        ans += omega[k] * f[degree];
      }
      A[size_t(i) * m + j] = ans % P;
    }
  }

  bool pencil = (b == 3);
  vector<Cell> saved;
  if (pencil)
    saved = A;
  int r = ge(A.data(), m, m);
  cout << "rank " << r << " / " << n;
  if (!pencil) {
    assert(r == n);
    cout << endl;
    return {};
  }
  vector<Cell> vals(nr);
  if (r != n - 1) {
    cout << " omitted" << endl;
    return {};
  }
  vector<int> x(m);
  for (int &v : x)
    v = rng() % P;
  for (int j = r - 1; j >= 0; j--) {
    int l = pivots[j], s = 0;
    for (int k = l + 1; k < m; k++)
      s += snap(A[j * m + k]) * x[k];
    assert(snap(A[j * m + l]) == 1);
    x[l] = mod(-s);
  }
  for (int j = 0; j < m; j++) {
    int sum = 0;
    for (int k = 0; k < m; k++)
      sum += saved[size_t(j) * m + k] * x[k];
    assert(!mod(sum));
  }
  for (int j = 0; j < nr; j++) {
    int ans = 0;
    for (int k = 0; k < m; k++) {
      auto y = times(planes[k], trial[j][0]), z = times(planes[k], trial[j][1]),
           t = times(planes[k], trial[j][2]);
      V yz = cross(y, z);
      int xyz = dot(yz, t);
      int f = x[k];
      for (int u = b; u < a; u++)
        f = mod(f * y[0]);
      for (int u = c; u < b; u++)
        f = mod(f * yz[2]);
      for (int u = 0; u < c; u++)
        f = mod(f * xyz);
      ans += f;
    }
    vals[j] = mod(ans);
  }
  for (auto z : vals)
    cout << " " << z;
  cout << endl;
  return vals;
}
int main() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  U a = randv<U>(), b = randv<U>();
  cout << "start";
  for (auto v : a)
    cout << " " << v;
  cout << "\ndirection";
  for (auto v : b)
    cout << " " << v;
  cout << endl;
  for (auto &row : trial)
    for (auto &v : row)
      v = randv<U>();
  vector<Cell> E;
  int t = 0;
  for (int x = 0; x < P && t < 10; x++) {
    omega = a;
    axpy(omega, x, b);
    if (!prepare())
      continue;
    bool bad = false;
    for (int mask = 1; mask < 128; mask++) {
      int sum = 0;
      for (int j = 0; j < 7; j++)
        if (mask >> j & 1)
          sum += omega[j];
      if (!mod(sum))
        bad = true;
    }
    if (bad)
      continue;
    cout << x << " ";
    auto row = test(6, 3, 3);
    if (row.empty())
      continue;
    E.insert(E.end(), row.begin(), row.end());
    t++;
  }
  int rank = ge(E.data(), t, nr);
  cout << "span " << rank << endl;
  assert(rank == 10);
  cout << "543 ";
  test(5, 4, 3);
  cout << "552 ";
  test(5, 5, 2);
}
