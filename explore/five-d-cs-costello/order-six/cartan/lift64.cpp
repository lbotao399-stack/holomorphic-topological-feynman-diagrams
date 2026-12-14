// Chord samples on the chart h_ij=1, with headers made by lift64.py.
#include "kernel.h"

namespace {
int edge[9][9];
constexpr int core[3] = {4, 5, 8};
constexpr int fold[3][3] = {{1, 0, 3}, {1, 2, 7}, {0, 2, 6}};

F power(F x, int n) {
  F y = 1;
  while (n) {
    if (n & 1)
      y = y * x;
    x = x * x;
    n >>= 1;
  }
  return y;
}

// B, h before varying x,y on stars 3 and 7.
F sample(const F B[3][3], const F v[3], int y0, int x1, int y1) {
  for (int i = 0; i < 3; i++)
    t[edge[i][core[i]]] = B[i][i];
  F K = 1;
  for (auto &row : fold) {
    auto [i, j, s] = row;
    F x = s == 7 ? x1 : 1, y = s == 3 ? y0 : s == 7 ? y1 : 1;
    F r[4] = {x, y, B[j][i] * x.inverse(), B[i][j] * y.inverse()};
    F S = r[0] + r[1] + r[2] + r[3];
    K = K * S;
    int a[4] = {i, j, core[j], core[i]};
    t[edge[a[2]][a[3]]] = v[i] * v[j];
    for (int l = 0; l < 4; l++) {
      t[edge[s][a[l]]] = r[l] * S;
      if (l)
        t[edge[a[l]][a[(l + 1) % 4]]] -= r[l] * r[(l + 1) % 4];
    }
  }
  solve();
  constexpr int perm[4] = {0, 1, 2, 3};
  return density(perm) * power(K, 8).inverse();
}

void grid(F d[3], const F X[3][3]) {
  F p[3], v[3], B[3][3];
  F det = d[0] * d[1] * d[2] - d[0] - d[1] - d[2] - 2;
  for (int i = 0; i < 3; i++)
    p[i] = X[i][0] + X[i][1] + X[i][2];
  for (int i = 0; i < 3; i++) {
    int j = (i + 1) % 3, k = (i + 2) % 3;
    v[i] = ((d[j] * d[k] - 1) * p[i] + (d[k] + 1) * p[j] + (d[j] + 1) * p[k]) *
           det.inverse();
    for (int l = 0; l < 3; l++)
      B[i][l] = v[i] * X[i][l];
  }
  F Z = sample(B, v, 1, 1, 1);
  F D = (Z - sample(B, v, 2, 1, 1)) * 2;
  // x^2, xy, x/y coefficients at star 7.
  F L = sample(B, v, 1, 2, 1) - Z;
  F I = sample(B, v, 1, 1, 2) - Z;
  F J = sample(B, v, 1, 1, 3) - Z;
  F G = (J - I * 2) * 3;
  F R = I + G * F(2).inverse();
  F E = (L - R - G) * F(3).inverse();
  F C = Z - D - E - R - G;
  F common = det * det * power(v[0] * v[1] * v[2], 7).inverse();
  F o[5] = {C * common, D * common * X[1][0].inverse(), E * common, R * common,
            G * common * X[1][2].inverse()};
  for (F u : o)
    std::cout.write(reinterpret_cast<char *>(&u.v), 4);
}

void vary(int j, F d[3], F X[3][3]) {
  constexpr int degree[3] = {2, 4, 3};
  if (j == 3) {
    grid(d, X);
    return;
  }
  X[2][j] = 1;
  for (int a = 0; a <= degree[j]; a++)
    for (int b = 0; b <= degree[j] - a; b++) {
      X[0][j] = a + 1;
      X[1][j] = b + 1;
      vary(j + 1, d, X);
    }
}
} // namespace
int main() {
  prepare();
  int i, j;
  for (int e = 1; e <= 18; e++) {
    std::cin >> i >> j;
    edge[i][j] = edge[j][i] = e;
    for (int a = 0; a < 6; a++)
      cycle[a][e] = (i == 3 + a) - (j == 3 + a);
    for (int a = 0; a < 2; a++)
      flow[a][e] = (i == 1 + a) - (j == 1 + a);
  }
  F X[3][3];
  for (int a = 3; a <= 8; a++)
    for (int b = 3; b <= 8; b++)
      for (int c = 3; c <= 8; c++) {
        F d[3] = {a, b, c};
        vary(0, d, X);
      }
}
