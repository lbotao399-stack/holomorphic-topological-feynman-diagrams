// Core replay. All densities are multiplied by the common sqrt(det M).
#ifdef NDEBUG
#error "Assertions required"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;
constexpr int p = 1000000007;
struct R {
  int v;
  R(int x = 0) : v(x < 0 ? x + p : x) {}
  R operator+(R x) const {
    int t = v + x.v;
    return t >= p ? t - p : t;
  }
  R operator-(R x) const { return v - x.v; }
  R operator*(R x) const { return int(int64_t(v) * x.v % p); }
  R inv() const {
    assert(v != 0);
    R a = *this, b = 1;
    for (int i = p - 2; i; i >>= 1) {
      if (i & 1)
        b = b * a;
      a = a * a;
    }
    return b;
  }
};
istream &operator>>(istream &s, R &a) {
  int n;
  s >> n;
  a = R(n);
  return s;
}

using Matrix = array<array<R, 6>, 6>;
R C[6][15], T[15];
Matrix M;
R det;
void invert() {
  Matrix A{};
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++) {
      M[i][j] = i == j;
      for (int e = 0; e < 15; e++)
        A[i][j] = A[i][j] + C[i][e] * T[e] * C[j][e];
    }
  det = 1;
  for (int i = 0; i < 6; i++) {
    for (int k = i + 1; !A[i][i].v && k < 6; k++) {
      swap(A[i], A[k]);
      swap(M[i], M[k]);
      det = R(0) - det;
    }
    det = det * A[i][i];
    R b = A[i][i].inv();
    for (int j = 0; j < 6; j++) {
      A[i][j] = A[i][j] * b;
      M[i][j] = M[i][j] * b;
    }
    for (int k = 0; k < 6; k++)
      if (k != i) {
        R t = A[k][i];
        for (int j = 0; j < 6; j++) {
          A[k][j] = A[k][j] - t * A[i][j];
          M[k][j] = M[k][j] - t * M[i][j];
        }
      }
  }
}
// Ordinary numerical Pfaffian. Expand by the partner of 0.
R pf(const Matrix &A) {
  R z = 0;
  for (int j = 1; j < 6; j++) {
    int k[4], n = 0;
    for (int i = 1; i < 6; i++)
      if (i != j)
        k[n++] = i;
    int a = k[0], b = k[1], c = k[2], d = k[3];
    z = z + R(j % 2 ? 1 : -1) * A[0][j] *
                (A[a][b] * A[c][d] - A[a][c] * A[b][d] + A[a][d] * A[b][c]);
  }
  return z;
}
R mixed(const Matrix &A, const Matrix &B, const Matrix &C) {
  R t = 0;
  for (R u : {R(-1), R(1)})
    for (R v : {R(-1), R(1)}) {
      Matrix X{};
      for (int i = 0; i < 6; i++)
        for (int j = i + 1; j < 6; j++)
          X[i][j] = A[i][j] + u * B[i][j] + v * C[i][j];
      t = t + u * v * pf(X);
    }
  return t * R(250000002);
}

using Column = array<R, 12>;
using Hol = array<Column, 18>;
R exterior(Hol a) {
  // Columns inserted velocity, T_1,...,T_14, and three fractions, in order.
  int origin[18];
  for (int j = 0; j < 18; j++)
    origin[j] = j;
  R scale = 1;
  for (int i = 0; i < 12; i++) {
    int j = 17;
    while (j >= i && !a[j][i].v)
      --j;
    if (j < i)
      return 0;
    if (j != i) {
      swap(origin[j], origin[i]);
      swap(a[j], a[i]);
      scale = R(0) - scale;
    }
    scale = scale * a[i][i];
    R t = a[i][i].inv();
    for (int k = i; k < 18; k++)
      a[k][i] = a[k][i] * t;
    for (int r = 0; r < 12; r++)
      if (r != i) {
        R q = a[i][r];
        for (int k = i; k < 18; k++)
          a[k][r] = a[k][r] - q * a[k][i];
      }
  }
  Matrix D[6]{}, E[6]{}, W[6][6]{};
  for (int k = 0; k < 18; k++) {
    int e = origin[k];
    if (e == 0 || e >= 15)
      continue;
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < 6; j++)
        if (C[i][e].v && C[j][e].v) {
          R l = C[i][e] * C[j][e];
          for (int m = 0; m < 6; m++) {
            R f = k < 12 ? R(0) - a[m + 12][k] : R(k == m + 12);
            D[m][i][j] = D[m][i][j] + l * f;
          }
        }
  }
  for (int m = 0; m < 6; m++)
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < 6; j++)
        for (int k = 0; k < 6; k++)
          E[m][i][j] = E[m][i][j] + M[i][k] * D[m][k][j];
  for (int m = 0; m < 6; m++)
    for (int n = m + 1; n < 6; n++)
      for (int i = 0; i < 6; i++)
        for (int j = i + 1; j < 6; j++)
          for (int k = 0; k < 6; k++)
            W[m][n][i][j] = W[m][n][i][j] + D[m][i][k] * E[n][k][j] -
                            D[n][i][k] * E[m][k][j];
  R z = 0;
  for (int j = 1; j < 6; j++) {
    int k[4], n = 0;
    for (int i = 1; i < 6; i++)
      if (i != j)
        k[n++] = i;
    int a = k[0], b = k[1], c = k[2], d = k[3];
    z = z + R(j % 2 ? 1 : -1) * (mixed(W[0][j], W[a][b], W[c][d]) -
                                 mixed(W[0][j], W[a][c], W[b][d]) +
                                 mixed(W[0][j], W[a][d], W[b][c]));
  }
  return scale * z;
}

int main() {
  R node[4], weight[4];
  for (auto &x : node)
    cin >> x;
  for (auto &x : weight)
    cin >> x;
  int g, tag;
  while (cin >> g >> tag) {
    R div;
    cin >> div;
    int e0[3];
    for (int &e : e0)
      cin >> e;
    for (auto &r : C)
      for (auto &x : r)
        cin >> x;
    R route[3][2][15], w[3][18][2];
    for (auto &r : route)
      for (auto &s : r)
        for (auto &x : s)
          cin >> x;
    bool active[3]{};
    for (int d = 0; d < 3; d++)
      for (auto &r : w[d])
        for (auto &x : r) {
          cin >> x;
          active[d] |= x.v != 0;
        }
    assert(cin);
    cout << g << ' ' << tag;
    for (int n = 1; n <= 3; n++) {
      for (int k = 0; k < 15; k++)
        T[k] = 1 + ((17 * g + 15485863 * n + 491 * k + 83 * k * k) *
                    int64_t(129 + 193 * k + 13 * k * g + n * 77)) %
                       50003;
      invert();
      R factor = (div * R(-8) * det * det * T[0]).inv();
      for (int e : e0)
        if ((14 - e) % 2)
          factor = R(0) - factor;
      R out[3]{};
      for (int m = 0; m < 64; m++) {
        R x[3], q = factor;
        for (int j = 0; j < 3; j++) {
          int i = (m >> (2 * j)) & 3;
          x[j] = node[i];
          q = q * weight[i];
        }
        Hol H{};
        for (int h = 0; h < 2; h++) {
          R f[15]{}, b[6]{}, u[6]{};
          for (int k : {h, 2}) {
            R sign = (k == 2 ? -1 : 1);
            for (int e = 0; e < 15; e++)
              f[e] = f[e] + sign * (route[k][0][e] * x[k] +
                                    route[k][1][e] * (R(1) - x[k]));
            for (int i = 0; i < 6; i++)
              H[k + 15][6 * h + i] = C[i][e0[k]] * T[e0[k]] * sign;
          }
          for (int i = 0; i < 6; i++)
            for (int e = 0; e < 15; e++)
              b[i] = b[i] + C[i][e] * T[e] * f[e];
          for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++)
              u[i] = u[i] + M[i][j] * b[j];
          for (int e = 1; e < 15; e++) {
            for (int i = 0; i < 6; i++)
              f[e] = f[e] - C[i][e] * u[i];
            for (int i = 0; i < 6; i++)
              H[e][6 * h + i] = C[i][e] * f[e];
          }
        }
        for (int d = 0; d < 3; d++)
          if (active[d]) {
            H[0] = {};
            int l = 0, j = 0;
            for (int e = 0; e < 15; e++) {
              bool marked = j < 3 && e == e0[j];
              for (int h = 0; h < 2; h++) {
                R y = w[d][l][h];
                if (marked)
                  y = y + x[j] * (w[d][l + 1][h] - y);
                for (int i = 0; i < 6; i++)
                  H[0][6 * h + i] = H[0][6 * h + i] - C[i][e] * T[e] * y;
              }
              l += marked ? 2 : 1;
              j += marked;
            }
            out[d] = out[d] + q * exterior(H);
          }
      }
      for (R z : out)
        cout << ' ' << z.v;
    }
    cout << '\n';
  }
}
