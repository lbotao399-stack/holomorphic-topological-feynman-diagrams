#include <array>
#include <cassert>
#include <cstdio>
using I = __int128_t;
constexpr int N = 19, H = 9, W = 16;
using Poly = std::array<I, N>;
Poly rotate(const Poly &v, int d) {
  Poly u{};
  for (int i = 0; i < N; i++)
    u[(i + d + 10 * N) % N] = v[i];
  return u;
}
void inc(Poly &v, const Poly &u, int s = 1) {
  for (int i = 0; i < N; i++)
    v[i] += s * u[i];
}
void muladd(Poly &v, const Poly &a, const Poly &b, int s) {
  for (int i = 0; i < N; i++)
    if (a[i])
      for (int j = 0; j < N; j++)
        v[(i + j) % N] += s * a[i] * b[j];
}
std::array<I, H + 1> sums{};
int count = 0;
void point(std::array<int, 5> z) {
  count++;
  Poly sym[W + 2]{};
  sym[0][0] = 1;
  for (int r : z)
    for (int j = 1; j <= W + 1; j++)
      inc(sym[j], rotate(sym[j - 1], r));
  Poly den{};
  den[(-2 * (z[0] + z[1] + z[2]) + 10 * N) % N] = 1;
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++)
      if (i != j && !(i < 3 && j >= 3))
        inc(den, rotate(den, z[i] - z[j]), -1);
  Poly jet[W + 1][H + 1]{};
  for (int a = 1; a <= W; a++) {
    Poly g{};
    for (int i = 0; i < 3; i++)
      inc(g, rotate(sym[a + 1], -z[i]));
    inc(g, sym[a], -1);
    for (int i = 0; i < N; i++)
      assert(g[i] >= 0);
    for (int k = 1; k <= H && k * a <= W; k++)
      for (int i = 0; i < N; i++)
        jet[a][k][(k * i) % N] = g[i];
  }
  Poly ext[H + 1][W + 1]{};
  ext[0][0][0] = 1;
  for (int h = 1; h <= H; h++)
    for (int w = h; w <= W; w++) {
      auto &v = ext[h][w];
      for (int k = 1; k <= h; k++)
        for (int a = 1; w - a * k >= h - k; a++) {
          if (h == k && w != a * k)
            continue;
          muladd(v, ext[h - k][w - a * k], jet[a][k], k % 2 ? 1 : -1);
        }
      for (auto &x : v) {
        assert(x >= 0 && x % h == 0);
        x /= h;
      }
      if (w == W)
        for (int i = 0; i < N; i++)
          sums[h] += den[i] * v[(N - i) % N];
    }
}
int main() {
  for (int a = 0; a < N; a++)
    for (int b = a + 1; b < N; b++)
      for (int c = b + 1; c < N; c++)
        for (int d = 0; d < N; d++)
          if (d != a && d != b && d != c)
            for (int e = d + 1; e < N; e++)
              if (e != a && e != b && e != c && (a + b + c + d + e) % N == 0)
                point({a, b, c, d, e});
  printf("grid %d labels %d\n", N, count);
  for (int h = 1; h <= H; h++) {
    I norm = (N - 1) * N * N * N;
    assert(sums[h] % norm == 0);
    printf("h %d dimension %lld\n", h, (long long)(sums[h] / norm));
  }
}
