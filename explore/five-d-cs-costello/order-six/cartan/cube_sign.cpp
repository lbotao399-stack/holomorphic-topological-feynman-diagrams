#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>

#include <cstdint>
#include <fstream>
#include <string>
using namespace std;
// Montgomery radix 2^52. Residues may be kept in [0,2P).
using UI = uint64_t;
using Big = __uint128_t;
UI P, invP;
constexpr UI R = UI(1) << 52;
constexpr UI mont(UI a, UI b, UI p, UI inv) {
  Big ab = Big(a) * b;
  UI u = (UI(ab) * inv) & (R - 1);
  return p + UI(ab >> 52) - UI((Big(u) * p) >> 52);
}
UI encode(UI a) { return Big(a) * R % P; }
UI decode(UI a) { return mont(a, 1, P, invP) % P; }

#ifdef __AVX512IFMA__
#include <immintrin.h>
using V = __m512i;
constexpr int lanes = 8;
V pvec, twice, ivec;
inline V mul(V a, V b) {
  V z = _mm512_setzero_si512();
  V l = _mm512_madd52lo_epu64(z, a, b);
  V u = _mm512_madd52lo_epu64(z, l, ivec);
  return _mm512_sub_epi64(_mm512_madd52hi_epu64(pvec, a, b),
                          _mm512_madd52hi_epu64(z, u, pvec));
}
inline V add(V a, V b) {
  V v = _mm512_add_epi64(a, b);
  return _mm512_min_epu64(v, _mm512_sub_epi64(v, twice));
}
inline V sub(V a, V b) {
  V v = _mm512_sub_epi64(a, b);
  return _mm512_min_epu64(v, _mm512_add_epi64(v, twice));
}
inline V broadcast(UI x) { return _mm512_set1_epi64(x); }
inline V load(const UI *t) { return _mm512_loadu_si512(t); }
inline void save(UI *t, V v) { _mm512_storeu_si512(t, v); }
#else
using V = UI;
constexpr int lanes = 1;
V pvec, twice, ivec;
inline V mul(V a, V b) { return mont(a, b, P, invP); }
inline V add(V a, V b) {
  V t = a + b;
  return t >= twice ? t - twice : t;
}
inline V sub(V a, V b) { return a >= b ? a - b : a + twice - b; }
inline V broadcast(UI x) { return x; }
inline V load(const UI *t) { return *t; }
inline void save(UI *t, V v) { *t = v; }
#endif
inline V field(long x) { return broadcast(encode(x < 0 ? P + x : UI(x))); }
struct Net {
  int M[3], el, F[12][2], C[12][5], momentum[3][2], combos[330][4], count;
  V one, c0, delta[3], w[3][3], gauss[3][3][3];
  void init(int id) {
    long n;
    cin >> count >> n;
    assert(count > 0 && count <= 330);
    for (auto &j : M)
      cin >> j;
    cin >> el;
    for (int j = 0; j < 12; ++j) {
      for (auto &z : F[j])
        cin >> z;
      for (auto &z : C[j])
        cin >> z;
    }
    for (auto &row : momentum)
      for (auto &z : row)
        cin >> z;
    for (int j = 0; j < count; j++)
      for (auto &z : combos[j])
        cin >> z;
    UI d[2], weights[2][2];
    for (int j = 0; j <= id; ++j) {
      cin >> P >> d[0] >> d[1];
      for (auto &row : weights)
        for (auto &z : row)
          cin >> z;
    }
    assert(cin && P < R / 16);
    invP = P;
    for (int i = 0; i < 6; ++i)
      invP *= 2 - P * invP;
    assert(P * invP == 1);
    pvec = broadcast(P);
    twice = broadcast(P * 2);
    ivec = broadcast(invP & (R - 1));
    one = field(1);
    c0 = field(n);
    for (int i = 0; i < 3; ++i) {
      int k = i == el;
      delta[i] = field(d[k]);
      for (int j = 0; j < 3; ++j)
        w[i][j] = field(weights[k][j == 1]);
    }
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
          gauss[i][j][k] = mul(mul(w[0][i], w[1][j]), w[2][k]);
  }
  // Positive lengths give nonzero pivots by the integral minor bound.
  inline V inverse(V a) const {
    V out = one;
    for (UI n = P - 2; n; n >>= 1, a = mul(a, a))
      if (n & 1)
        out = mul(out, a);
    return out;
  }
  static V contract(const V *I, const V *H) {
#include "generated.h"
  }
  V eval(V *T) const {
    V A[5][10]{}, U = one;
    for (int i = 0; i < 5; i++) {
      A[i][i + 5] = one;
      for (int j = 0; j < 5; j++)
        for (int e = 0; e < 12; e++) {
          int c = C[e][i] * C[e][j];
          if (c)
            A[i][j] = c > 0 ? add(A[i][j], T[e]) : sub(A[i][j], T[e]);
        }
    }
    for (int i = 0; i < 5; i++) {
      U = mul(U, A[i][i]);
      V z = inverse(A[i][i]);
      for (int j = i; j < 10; j++)
        A[i][j] = mul(A[i][j], z);
      for (int j = 0; j < 5; j++)
        if (j != i) {
          V v = A[j][i];
          for (int k = i; k < 10; k++)
            A[j][k] = sub(A[j][k], mul(v, A[i][k]));
        }
    }
    V H[11][12]{}, B[330];
    for (int i = 0; i < 11; i++) {
      V v[5]{};
      for (int c = 0; c < 5; c++)
        if (C[i][c])
          for (int j = 0; j < 5; j++)
            v[j] =
                C[i][c] > 0 ? add(v[j], A[c][j + 5]) : sub(v[j], A[c][j + 5]);
      for (int j = 0; j < 12; j++)
        for (int c = 0; c < 5; c++)
          if (C[j][c])
            H[i][j] = C[j][c] > 0 ? add(H[i][j], v[c]) : sub(H[i][j], v[c]);
    }
    for (int f = 0; f < count; ++f) {
      auto [i, j, k, l] = combos[f];
      B[f] = add(mul(H[i][j], H[k][l]),
                 add(mul(H[i][k], H[j][l]), mul(H[i][l], H[j][k])));
    }
    // Each current is affine in the three signed position displacements.
    V center[22]{}, step[3][22]{};
    for (int m = 0; m < 3; m++) {
      int j = M[m];
      assert(j < 11);
      for (int i = 0; i < 11; i++) {
        V proj = sub(i == j ? one : V{}, mul(H[i][j], T[j]));
        for (int d = 0; d < 2; d++) {
          int a = 2 * F[j][d] - momentum[m][d], idx = 2 * i + d;
          if (a)
            center[idx] =
                add(center[idx],
                    mul(proj, field(a * (long)((P + 1) / 2) % long(P))));
          if (momentum[m][d])
            step[m][idx] =
                mul(proj, momentum[m][d] > 0 ? sub(V{}, delta[m]) : delta[m]);
        }
      }
    }
    // Add any routing supported away from the three marked paths.
    for (int j = 0; j < 12; ++j) {
      if (j == M[0] || j == M[1] || j == M[2] || (!F[j][0] && !F[j][1]))
        continue;
      for (int i = 0; i < 11; ++i) {
        V proj = sub(i == j ? one : V{}, mul(H[i][j], T[j]));
        for (int d = 0; d < 2; ++d)
          if (F[j][d])
            center[2 * i + d] =
                add(center[2 * i + d], mul(proj, field(F[j][d])));
      }
    }
    // Tensor product of the three-node position rules.
    V sum{};
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        V uv[22];
        for (int n = 0; n < 22; n++) {
          V v = i == 0   ? sub(center[n], step[0][n])
                : i == 1 ? center[n]
                         : add(center[n], step[0][n]);
          uv[n] = j == 0 ? sub(v, step[1][n]) : j == 1 ? v : add(v, step[1][n]);
        }
        for (int k = 0; k < 3; k++) {
          V I[22];
          for (int n = 0; n < 22; n++)
            I[n] = k == 0   ? sub(uv[n], step[2][n])
                   : k == 1 ? uv[n]
                            : add(uv[n], step[2][n]);
          sum = add(sum, mul(gauss[i][j][k], contract(I, B)));
        }
      }
    V u2 = mul(U, U);
    return mul(mul(sum, c0), mul(U, mul(u2, u2)));
  }
};
UI invert(UI n) {
  UI y = 1;
  for (UI k = P - 2; k; k >>= 1, n = Big(n) * n % P)
    if (k & 1)
      y = Big(n) * y % P;
  return y;
}
void interpolate(vector<UI> &v) {
  UI w[5][5];
  for (int x = 1; x <= 5; x++) {
    long a[6] = {1}, den = 1;
    for (int y = 1; y <= 5; y++)
      if (y != x) {
        den *= x - y;
        for (int j = 5; j >= 1; j--)
          a[j] = a[j - 1] - y * a[j];
        a[0] *= -y;
      }
    for (int j = 0; j < 5; j++)
      w[j][x - 1] = encode(Big((P + a[j]) % P) * invert((P + den) % P) % P);
  }
  int N = int(v.size());
  for (int stride = 1; stride < N; stride *= 5)
    for (int start = 0; start < N; start += stride * 5)
      for (int z = 0; z < stride; z++) {
        UI row[5], out[5]{};
        for (int j = 0; j < 5; j++)
          row[j] = v[start + z + j * stride];
        for (int j = 0; j < 5; j++)
          for (int h = 0; h < 5; h++)
            out[j] += mont(row[h], w[j][h], P, invP);
        for (int j = 0; j < 5; j++)
          v[start + z + j * stride] = out[j] % P;
      }
}
int main(int argc, char **argv) {
  assert(argc == 4);
  Net net;
  net.init(stoi(argv[1]));
  int n = stoi(argv[2]), N = 1;
  assert(n >= 1 && n <= 11);
  for (int i = 0; i < n; i++)
    N *= 5;
  vector<UI> v(N + lanes);
#pragma omp parallel for schedule(static)
  for (int idx = 0; idx < N; idx += lanes) {
    UI Z[11][lanes];
    V T[12];
    for (int i = 0; i < lanes; ++i) {
      int a = idx + i;
      for (int j = 0; j < 11; j++) {
        Z[j][i] = encode(1 + a % 5);
        a /= 5;
      }
    }
    for (int j = 0; j < 11; j++)
      T[j] = load(Z[j]);
    T[11] = net.one;
    save(&v[idx], net.eval(T));
  }
  v.resize(N);
  interpolate(v);
  UI nz = 0, np = 0;
  int64_t lo = 0, hi = 0;
  ofstream out(argv[3], ios::binary);
  static_assert(sizeof(int) == 4);
  int endian = 1;
  assert(*reinterpret_cast<char *>(&endian));
  for (int i = 0; i < N; i++) {
    UI x = decode(v[i]);
    int64_t y = x > P / 2 ? int64_t(x) - int64_t(P) : int64_t(x);
    if (!y)
      continue;
    ++nz;
    np += y > 0;
    lo = min(lo, y);
    hi = max(hi, y);
    out.write((const char *)&i, 4);
    out.write((const char *)&y, 8);
  }
  out.close();
  assert(out.good());
  cout << P << " " << nz << " " << np << " " << lo << " " << hi << " " << endl;
  return 0;
}
