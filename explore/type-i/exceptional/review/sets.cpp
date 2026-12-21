#include <algorithm>
#include <cassert>
constexpr int P = 10007;
static int inv[P];
static int det(int z[8][8]) {
  int sign = 1;
  for (int j = 7; j >= 0; j--) {
    int i = j;
    while (i >= 0 && z[i][j] % P == 0)
      --i;
    if (i == -1)
      return 0;
    if (i != j) {
      std::swap(z[i], z[j]);
      sign = -sign;
    }
    int v = (z[j][j] % P + P) % P;
    sign = sign * v % P;
    for (int k = 0; k < j; k++)
      z[j][k] %= P;
    for (i = 0; i < j; i++) {
      int s = (z[i][j] % P) * inv[v] % P;
      for (int k = 0; k < j; k++)
        z[i][k] -= s * z[j][k];
    }
  }
  return sign;
}
extern "C" void subsets(int m, int n, const int *arrays, const int *pos,
                        int *dest) {
  inv[1] = 1;
  for (int i = 2; i < P; i++)
    inv[i] = P - (P / i) * inv[P % i] % P;
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      int z[8][8]{};
      for (int r = 0; r < 8; r++) {
        auto u = pos[8 * i + r];
        if (u < 0)
          break;
        const int *a = arrays + 64 * (u * n + j);
        for (int h = 0; h < 8; h++)
          for (int k = 0; k < 8; k++)
            z[h][k] += a[8 * h + k];
      }
      dest[n * i + j] = det(z);
    }
  }
}
