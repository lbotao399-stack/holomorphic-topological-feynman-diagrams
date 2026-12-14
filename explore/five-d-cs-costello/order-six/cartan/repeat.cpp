// Diagonal extension on the two changing members of class 1095.
#include "kernel.h"

namespace {
int edge[9][9];
constexpr int core[3] = {3, 7, 6};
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
int motion;
F sample(const F B[9], const F v[3], int active, int m, int n) {
  t[edge[0][3]] = B[0];
  t[edge[1][3]] = B[1];
  t[edge[1][7]] = B[3];
  t[edge[2][6]] = B[8];
  t[edge[3][6]] = v[0] * v[2];
  t[edge[7][6]] = v[1] * v[2];
  F K = 1;
  auto star = [&](int c, std::array<int, 4> a, F A, F D) {
    F x = c == active ? m : 1, y = c == active ? n : 1;
    F r[4] = {x, y, A * x.inverse(), D * y.inverse()};
    F S = r[0] + r[1] + r[2] + r[3];
    K = K * S;
    for (int j = 0; j < 4; j++) {
      t[edge[c][a[j]]] = S * r[j];
      int e = edge[a[j]][a[(j + 1) % 4]];
      if (e)
        t[e] -= r[j] * r[(j + 1) % 4];
    }
  };
  star(4, {2, 0, 3, 6}, B[2], B[5]);
  star(5, {1, 7, 6, 3}, B[7], v[0] * v[1]);
  if (motion == 1)
    star(8, {1, 2, 6, 7}, B[6], B[4]);
  else
    star(8, {2, 1, 7, 6}, B[4], B[6]);
  solve();
  constexpr int perm[4] = {0, 1, 2, 3};
  return density(perm) * power(K, 8).inverse();
}
void grid(F d[3], F X[9]) {
  F v[3], B[9],
      p[3] = {X[0] + X[1] + X[2], X[3] + X[4], X[5] + X[6] + X[7] + X[8]};
  F det = d[0] * d[1] * d[2] - d[0] - d[1] - d[2] - 2;
  for (int i = 0; i < 3; i++) {
    int j = (i + 1) % 3, k = (i + 2) % 3;
    v[i] = ((d[j] * d[k] - 1) * p[i] + (d[k] + 1) * p[j] + (d[j] + 1) * p[k]) *
           det.inverse();
  }
  for (int i = 0; i < 9; i++)
    B[i] = v[i < 3 ? 0 : i < 5 ? 1 : 2] * X[i];
  F base = sample(B, v, 0, 1, 1), c = base, out[7];
  F common = det * det * power(v[0] * v[1] * v[2], 7).inverse() * v[2] *
             v[1].inverse();
  int j = 1;
  auto recover = [&](int s, F a, F b) {
    F L = sample(B, v, s, 2, 1) - base, I = sample(B, v, s, 1, 2) - base,
      J = sample(B, v, s, 1, 3) - base;
    F G = (J - I * 2) * 3, R = I + G * F(2).inverse(),
      E = (L - R - G) * F(3).inverse();
    c -= E + R + G;
    out[j++] = E;
    out[j++] = R * a;
    out[j++] = G * b;
  };
  if (motion == 1)
    recover(5, v[1], v[1].inverse());
  else {
    F D = (base - sample(B, v, 4, 1, 2)) * 2;
    c -= D;
    out[j++] = D * X[5].inverse();
  }
  recover(8, 1, motion == 1 ? X[4].inverse() : X[6].inverse());
  out[0] = c;
  for (int i = 0; i < j; i++) {
    F u = out[i] * common;
    std::cout.write(reinterpret_cast<char *>(&u.v), 4);
  }
}
} // namespace
int main() {
  prepare();
  std::cin >> motion;
  assert(motion == 1 || motion == 2);
  for (int e = 1; e <= 18; e++) {
    int i, j;
    std::cin >> i >> j;
    edge[i][j] = edge[j][i] = e;
    for (int a = 0; a < 6; a++)
      cycle[a][e] = (i == 3 + a) - (j == 3 + a);
    for (int a = 0; a < 2; a++)
      flow[a][e] =
          (i == (a ? 3 - motion : motion)) - (j == (a ? 3 - motion : motion));
  }
  for (int a = 3; a <= 8; a++)
    for (int b = 3; b <= 9; b++)
      for (int c = 3; c <= 8; c++) {
        F d[3] = {a, b, c};
        for (int l = 1; l <= 4; l++)
          for (int i = 0; i <= 4 - motion; i++)
            for (int j = 0; i + j <= 4 - motion; j++)
              for (int k = 0; i + j + k <= 4 - motion; k++)
                for (int u = 0; u <= 2 + motion; u++)
                  for (int w = 0; u + w <= 2 + motion; w++) {
                    F X[9] = {l, i + 1, u + 1, j + 1, w + 1, 1, 1, k + 1, 1};
                    grid(d, X);
                  }
      }
}
