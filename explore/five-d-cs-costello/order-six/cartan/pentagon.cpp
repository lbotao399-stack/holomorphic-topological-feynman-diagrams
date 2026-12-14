#include "kernel.h"
namespace {
int edge[9][9];
int motion;
F powi(F u, int n) {
  if (n < 0)
    return powi(u.inverse(), -n);
  F z = 1;
  for (int i = 0; i < n; i++)
    z = z * u;
  return z;
}
F sample(const F B[9], const F v[3], F W, F Y, int k, int x, int y) {
  t[edge[0][4]] = B[0];
  t[edge[1][5]] = B[4];
  t[edge[2][8]] = B[8];
  t[edge[4][5]] = v[0] * v[1];
  t[edge[5][8]] = v[1] * v[2];
  F K = 1;
  auto star = [&](int c, std::array<int, 4> a, F A, F D) {
    F p = c == k ? x : 1, q = c == k ? y : 1;
    F r[4] = {p, q, A * p.inverse(), D * q.inverse()};
    F S = p + q + r[2] + r[3];
    K = K * S;
    for (int j = 0; j < 4; j++) {
      t[edge[c][a[j]]] = r[j] * S;
      int e = edge[a[j]][a[(j + 1) % 4]];
      if (e)
        t[e] -= r[j] * r[(j + 1) % 4];
    }
  };
  int a[5] = {0, 2, 8, 5, 4};
  F r[5] = {W, W.inverse(), v[2] * W.inverse(), Y * v[1], W * v[0]};
  F S = 0;
  for (auto x : r)
    S += x;
  for (int j = 0; j < 5; j++) {
    t[edge[6][a[j]]] = r[j] * S;
    int e = edge[a[j]][a[(j + 1) % 5]];
    if (e)
      t[e] -= r[j] * r[(j + 1) % 5];
  }
  F h0 = B[3] - r[0] * r[3], h1 = B[5] - r[1] * r[3];
  star(3, {1, 0, 4, 5}, B[1], h0);
  if (motion == 1)
    star(7, {1, 2, 8, 5}, B[7], h1);
  else
    star(7, {2, 1, 5, 8}, h1, B[7]);
  solve();
  constexpr int perm[4] = {0, 1, 2, 3};
  return F(-1) * density(perm) * (powi(K, 8) * powi(S, 7)).inverse();
}
void grid(F d[3], F X[9], F W, F Y, F out[5]) {
  F v[3], B[9],
      p[3] = {X[0] + X[1] + X[2], X[3] + X[4] + X[5], X[6] + X[7] + X[8]};
  F det = d[0] * d[1] * d[2] - d[0] - d[1] - d[2] - 2;
  for (int i = 0; i < 3; i++) {
    int j = (i + 1) % 3, k = (i + 2) % 3;
    v[i] = ((d[j] * d[k] - 1) * p[i] + (d[k] + 1) * p[j] + (d[j] + 1) * p[k]) *
           det.inverse();
    for (int j = 0; j < 3; j++)
      B[3 * i + j] = v[i] * X[3 * i + j];
  }
  F base = sample(B, v, W, Y, 0, 1, 1), c = base;
  F common =
      det * det * (powi(v[0], 8) * powi(v[1], 6) * powi(v[2], 8)).inverse();
  int j = 1;
  if (motion == 1) {
    F g = (base - sample(B, v, W, Y, 3, 1, 2)) * 2;
    out[j++] = g;
    c -= g;
  }
  F L = sample(B, v, W, Y, 7, 2, 1) - base,
    I = sample(B, v, W, Y, 7, 1, 2) - base,
    J = sample(B, v, W, Y, 7, 1, 3) - base;
  F G = (J - I * 2) * 3, R = I + G * F(2).inverse(),
    E = (L - R - G) * F(3).inverse();
  c -= E + R + G;
  out[j++] = E;
  out[j++] = R;
  out[j++] = G;
  out[0] = c;
  for (int t = 0; t < j; t++)
    out[t] = out[t] * common;
}
void prepare_data() {
  prepare();
  std::cin >> motion;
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
}
} // namespace
int main() {
  prepare_data();
  int n;
  std::cin >> n;
  F x[11], q[11];
  for (int i = 0; i < 11; i++) {
    int z;
    std::cin >> z;
    x[i] = q[i] = z;
  }
  for (int k = 0; k < n; k++) {
    F d[3] = {x[0], x[1], x[2]},
      B[9] = {x[3], x[5], 1, x[4], 1, x[7], 1, x[6], x[8]}, out[5];
    grid(d, B, x[9], x[10], out);
    for (int j = 0; j < 6 - motion; j++)
      std::cout.write(reinterpret_cast<char *>(&out[j].v), 4);
    for (int i = 0; i < 11; i++)
      x[i] = x[i] * q[i];
  }
}
