// C++17. One and two cubics, including a vertical momentum pencil.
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
  if (!dot(cross(r[0], r[1]), r[2]))
    return plane(sgn);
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
int d1(int a, int b, int c, const W &w, V x, V y, V z, V h) {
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
    int f[4] = {1};
    for (int t = 0; t < a; t++) {
      int u = t < a - b ? x[0] : t < a - c ? xy[2] : xyz;
      int v = t < a - b ? l1 : t < a - c ? l2 : l3;
      for (int l = min(3, t + 1); l > 0; l--)
        f[l] = (u * f[l] + v * f[l - 1]) % P;
      f[0] = u * f[0] % P;
    }
    ans += omega[k] * f[3];
  }
  return ans % P;
}
struct Quad {
  int a, b, c, d;
};
Quad three(int a, int b, int c, int d, int e, int f) {
  int t = a * c % P, s = (a * d + b * c) % P, r = b * d % P;
  return {t * e, (t * f + s * e), (s * f + r * e), r * f};
}
Quad quad(int a, int b, int c, int d, int k) {
  switch (k) {
  case 0:
    return three(c, d, c, d, c, d);
  case 1:
    return three(a, b, c, d, c, d);
  case 2:
    return three(a, b, a, b, c, d);
  default:
    return three(a, b, a, b, a, b);
  }
}
Quad reduce(Quad q) { return {mod(q.a), mod(q.b), mod(q.c), mod(q.d)}; }
int pairQ(Quad q, Quad t) {
  return (q.a * t.d + q.b * t.c + q.c * t.b + q.d * t.a) % P;
}
int mix(int a, int b, int c, W const &w, V x, V y, V z) {
  auto xy = cross(x, y), yz = cross(y, z), zx = cross(z, x);
  int B = xy[2], C = dot(xy, z), ans = 0;
  int wi[7], wj[7], vi[7], vj[7];
  for (int i = 0; i < 7; i++) {
    wi[i] = mod(w[i][0] * y[1] - w[i][1] * y[0]);
    wj[i] = mod(x[0] * w[i][1] - x[1] * w[i][0]);
    vi[i] = dot(w[i], yz);
    vj[i] = dot(w[i], zx);
  }
  int coef[4] = {};
  if (c == 2) {
    coef[1] = 4;
    coef[2] = 12;
    coef[3] = 4;
  } else if (b == 6 && c == 3) {
    coef[0] = 1;
    coef[1] = 9;
    coef[2] = 9;
    coef[3] = 1;
  } else if (b == 5 && c == 3) {
    coef[0] = 1;
    coef[1] = 6;
    coef[2] = 3;
  } else if (b == 5 && c == 4) {
    coef[0] = 4;
    coef[1] = 6;
  } else
    assert(false);
  int lo = c == 2, hi = b == 5 ? b - c : 3;
  for (int i = 0; i < 7; i++) {
    Quad left[4];
    for (int k = lo; k <= hi; k++) {
      if (b == 5) {
        switch (k + c - 3) {
        case 0:
          left[k] = three(x[0], w[i][0], B, wi[i], B, wi[i]);
          break;
        case 1:
          left[k] = three(x[0], w[i][0], B, wi[i], C, vi[i]);
          break;
        case 2:
          left[k] = three(x[0], w[i][0], C, vi[i], C, vi[i]);
          break;
        }
      } else
        left[k] = quad(B, wi[i], C, vi[i], b - c - k);
      left[k] = reduce(left[k]);
    }
    int row = 0;
    for (int j = 0; j < 7; j++) {
      auto h = cross(w[i], w[j]);
      int d = h[2], e = dot(h, z);
      int f = 0;
      for (int k = lo; k <= hi; k++)
        f += coef[k] * pairQ(left[k], quad(wj[j], d, vj[j], e, k));
      row += omega[j] * mod(f);
    }
    ans += omega[i] * mod(row);
  }
  return ans % P;
}
using T = vector<Cell>;
void mul(int m, int n, int k, Cell *a, int da, Cell *b, int db, Cell *c,
         int dc) {
  for (int off = 0; off < k; off += 64)
    multiply(m, n, min(64, k - off), a + off, da, b + off * db, db, c, dc,
             off > 0);
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      c[i * dc + j] %= P;
}
T nullspace(T &a, int m, int r) {
  int n = m - r;
  T res(m * n);
  int p = 0;
  for (int j = 0; j < m; j++) {
    if (p < r && pivots[p] == j)
      p++;
    else
      res[j * n + j - p] = 1;
  }
  T s(r * n);
  int px = r;
  for (int end = m; end > 0; end -= 64) {
    int start = max(end - 64, 0);
    while (px > 0 && pivots[px - 1] >= start) {
      int i = --px, j = pivots[i];
      assert(a[i * m + j] == 1);
      for (int k = 0; k < n; k++) {
        int v = s[i * n + k];
        for (int t = j + 1; t < end; t++)
          v += a[i * m + t] * res[t * n + k];
        res[j * n + k] = mod(-v);
      }
    }
    if (px)
      multiply(px, n, end - start, a.data() + start, m, res.data() + start * n,
               n, s.data(), n, true);
  }
  return res;
}
using Triple = array<U, 3>;
int eval(const W &w, const Triple &t, int a, int b, int c) {
  auto x = times(w, t[0]), y = times(w, t[1]), z = times(w, t[2]);
  auto h = cross(x, y);
  int p = dot(h, z), ans = 1;
  for (int i = 0; i < a - b; i++)
    ans = mod(ans * x[0]);
  for (int i = 0; i < b - c; i++)
    ans = mod(ans * h[2]);
  for (int i = 0; i < c; i++)
    ans = mod(ans * p);
  return ans;
}
int order7() {
  int t = 2;
  for (int i = 1; i < P; i++) {
    int v = 1;
    for (int k = 0; k < 7; k++)
      v = mod(v * t);
    if (v == 1)
      return t;
    t++;
  }
  abort();
}
void check(int b, int c, int count, int nrows) {
  int a = 6, n = dim(a, b, c), m = n + 32;
  int g = order7();
  vector<Triple> samples;
  for (int i = 0; i < nrows; i++)
    samples.push_back({randv<U>(), randv<U>(), randv<U>()});
  T results;
  int ncol = 0;
  vector<int> used;
  for (int t = 1, done = 0; done < count; t++) {
    if (find(used.begin(), used.end(), t) != used.end())
      continue;
    int v = t;
    for (int i = 0; i < 7; i++) {
      omega[i] = mod(1 + v);
      v = mod(v * g);
    }
    if (!prepare())
      continue;
    cout << "point " << b << c << " " << t << " " << m << flush;
    vector<W> planes;
    for (int j = 0; j < m; j++)
      planes.push_back(plane(j % 2));
    T A(size_t(m) * m);
    for (int i = 0; i < m; i++) {
      auto X = randv<U>(), Y = randv<U>(), Z = randv<U>();
      auto h = randv<V>();
      for (int j = 0; j < m; j++) {
        W const &w = planes[j];
        auto x = times(w, X), y = times(w, Y), z = times(w, Z);
        A[size_t(i) * m + j] =
            c == 1 ? d1(a, b, c, w, x, y, z, h) : mix(a, b, c, w, x, y, z);
      }
    }
    int r = ge(A.data(), m, m);
    cout << " rank " << r << ' ' << n - r << flush;
    assert(r <= n && n - r < 900);
    int f = m - r;
    auto N = nullspace(A, m, r);
    A.clear();
    A.shrink_to_fit();
    vector<int> idx;
    for (int offset = 0, q = t; offset < 7; offset++, q = mod(q * g)) {
      used.push_back(q);
      if (done >= count)
        break;
      T E(size_t(nrows) * m), L(nrows * f);
      for (int i = 0; i < nrows; i++)
        for (int j = 0; j < m; j++)
          E[i * m + j] = eval(planes[j], samples[i], a, b, c);
      mul(nrows, f, m, E.data(), m, N.data(), f, L.data(), f);
      if (offset == 0) {
        auto x = L;
        int h = ge(x.data(), nrows, f);
        cout << " null eval " << h << endl;
        assert(h == n - r);
        idx = pivots;
      }
      for (int col : idx)
        for (int i = 0; i < nrows; i++)
          results.push_back(L[i * f + col]);
      ncol += idx.size();
      for (auto &w : planes)
        rotate(w.begin(), w.begin() + 1, w.end());
      done++;
    }
  }
  int rank = ge(results.data(), ncol, nrows);
  cout << "joint " << b << c << " " << ncol << " " << rank << " " << ncol - rank
       << endl;
  assert(ncol == rank);
}
using F = array<V, 4>;
int det(F const &x, U const &r) {
  int ans = 0;
  for (int j = 0; j < 4; j++) {
    int f = dot(x[(j + 1) % 4], cross(x[(j + 2) % 4], x[(j + 3) % 4]));
    ans += (j % 2 ? 1 : -1) * f * r[j];
  }
  return mod(ans);
}
struct Col {
  W w;
  U p;
};
Col randomcol(int j) {
  W w = plane(j % 2);
  U z1{}, z2{}, p{};
  for (int i = 0; i < 7; i++) {
    z1[i] = w[i][0];
    z2[i] = w[i][1];
  }
  auto lift = [&]() {
    auto u = randv<U>();
    U one;
    one.fill(1);
    axpy(u, mod(-inner(u, one) * inv[inner(one, one)]), one);
    return u;
  };
  for (;;) {
    auto a = lift(), b = lift(), v = lift();
    int A = inner(z1, a), B = inner(z1, b), C = inner(z2, a), D = inner(z2, b);
    int s = inv[mod(A * D - B * C)];
    if (!s)
      continue;
    int e = inner(z1, v), f = inner(z2, v);
    axpy(v, mod((B * f - D * e) * s), a);
    axpy(v, mod((C * e - A * f) * s), b);
    assert(!inner(v, z1) && !inner(v, z2));
    U z3{};
    for (int i = 0; i < 7; i++)
      z3[i] = w[i][2];
    if (inner(z3, v))
      return {w, v};
  }
}
int pairu(U x, U y) {
  int v = 0;
  for (int i = 0; i < 7; i++)
    v += x[i] * y[i];
  return mod(v);
}
int cubic(Col const &col, array<U, 4> const &trials, U const &h) {
  F x;
  U r{};
  for (int j = 0; j < 4; j++) {
    x[j] = times(col.w, trials[j]);
    r[j] = pairu(col.p, trials[j]);
  }
  int L1 = x[0][0], L2 = cross(x[0], x[1])[2], L4 = det(x, r);
  V z{};
  int e = 0;
  for (int j = 0; j < 4; j++) {
    F y = x;
    U s = r;
    y[j] = V{};
    s[j] = h[j];
    e += det(y, s);
    for (int k = 0; k < 3; k++) {
      s[j] = 0;
      y[j] = V{};
      y[j][k] = h[j];
      z[k] += det(y, s);
    }
  }
  e = mod(e);
  for (auto &i : z)
    i = mod(i);
  V t{};
  for (int k = 0; k < 3; k++)
    t[k] = mod(h[0] * x[1][k] - h[1] * x[0][k]);
  int ans = 0;
  for (int i = 0; i < 7; i++) {
    auto w = col.w[i];
    int p1 = mod(w[0] * h[0]), p2 = cross(w, t)[2],
        p4 = mod(dot(z, w) + e * col.p[i]);
    int q1 = mod(L1 * L4), q2 = mod(L1 * p4 + L4 * p1), q3 = mod(p1 * p4);
    int a2 = mod(L2 * L2), b2 = mod(p2 * p2), ab = mod(L2 * p2);
    ans += omega[i] * mod(4 * q1 * mod(ab * b2) + 6 * q2 * mod(a2 * b2) +
                          4 * q3 * mod(ab * a2));
  }
  return mod(ans);
}
void fourth() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  do {
    omega = randv<U>();
  } while (!prepare());
  int n = 5376, m = n + 80;
  vector<Col> cols;
  for (int j = 0; j < m; j++)
    cols.push_back(randomcol(j));
  vector<Cell> A(size_t(m) * m);
  for (int i = 0; i < m; i++) {
    array<U, 4> t{randv<U>(), randv<U>(), randv<U>(), randv<U>()};
    auto h = randv<U>();
    for (int j = 0; j < m; j++)
      A[size_t(i) * m + j] = cubic(cols[j], t, h);
  }
  int r = ge(A.data(), m, m);
  cout << "6511 " << n << " " << r << " " << n - r << endl;
  assert(r == n);
}

W split_plane(int sgn) {
  V a = randv<V>();
  V r[3] = {randv<V>(), randv<V>(), randv<V>()};
  W w{};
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
int mix654(int a, int b, int c, W const &w, V x, V y, V z) {
  auto xy = cross(x, y), yz = cross(y, z), zx = cross(z, x);
  V yx;
  for (int k = 0; k < 3; k++)
    yx[k] = mod(y[k] - x[k]);
  int B = xy[2], C = dot(xy, z), ans = 0;
  int wi[6], wj[6], vi[6], vj[6];
  for (int i = 0; i < 6; i++) {
    wi[i] = mod(w[i][0] * y[1] - w[i][1] * y[0]);
    wj[i] = mod(w[i][0] * yx[1] - w[i][1] * yx[0]);
    vi[i] = dot(w[i], yz);
    vj[i] = mod(vi[i] + dot(w[i], zx));
  }
  for (int i = 0; i < 6; i++) {
    for (int j = 0; j < 6; j++) {
      auto h = cross(w[i], w[j]);
      int d = h[2], e = dot(h, z);
      const int xu = x[0], xi = w[i][0], xj = w[j][0];
      int f[4][4] = {};
      f[0][0] = 1;
      auto mul = [&](int a0, int b0, int c0, int d0, int m) {
        for (int l = m; l >= 0; l--)
          for (int k = m; k >= 0; k--) {
            f[l][k] = (a0 * f[l][k] + (l ? b0 * f[l - 1][k] : 0) +
                       (k ? c0 * f[l][k - 1] : 0) +
                       (k && l ? d0 * f[l - 1][k - 1] : 0)) %
                      P;
          }
      };
      int n = 0;
      if (a > b) {
        mul(xu, xi, xj, 0, 1);
        ++n;
      }
      for (int k = 0; k < b - c; k++)
        mul(B, wi[i], wj[j], d, min(++n, 3));
      for (int k = 0; k < c; k++)
        mul(C, vi[i], vj[j], e, min(++n, 3));
      ans += (i + 1) * (j + 1) * f[3][3];
    }
  }
  return ans % P;
}
void doubled() {
  rng.seed(20261222);
  int n = dim(6, 5, 4), m = n + 66;
  vector<W> planes;
  for (int j = 0; j < m; j++)
    planes.push_back(split_plane(j % 2));
  T A(size_t(m) * m);
  for (int i = 0; i < m; i++) {
    auto X = randv<U>(), Y = randv<U>(), Z = randv<U>();
    for (int j = 0; j < m; j++) {
      W const &w = planes[j];
      auto x = times(w, X), y = times(w, Y), z = times(w, Z);
      A[size_t(i) * m + j] = mix654(6, 5, 4, w, x, y, z);
    }
  }
  int r = ge(A.data(), m, m);
  cout << "654 " << n << " " << r << " " << n - r << endl;
  assert(r == n);
}
int main() {
  fourth();
  doubled();
  rng.seed(20261222);
  check(6, 1, 11, 55);
  check(6, 3, 11, 110);
  check(5, 3, 11, 950);
  check(6, 2, 11, 2300);
}
