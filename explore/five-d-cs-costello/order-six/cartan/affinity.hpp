// Directed loss of pointwise weighted AM-GM, integrated in simplex shape.
// Included inside riesz and only used in the calibrated runs.
#ifdef MESH_GEOMETRIC
#include "star_bl.hpp"
#endif
constexpr int powers = 8;
using Vec = array<int, powers>;
Vec betaG[q + 1], betaF[q + 1];
void shape_tables(FILE *file) {
#ifdef MESH_GEOMETRIC
  bl_tables(file);
#endif
  for (Vec *v : {betaF, betaG}) {
    assert(fread(v, sizeof(Vec), q + 1, file) == q + 1);
    for (int i = 1; i <= q; i++)
      for (int u : v[i])
        assert(abs(u) < 80 * N);
  }
}
struct Shape {
  int R = 0, T = 0;
  Vec value = {};
  void add(int r, int b) {
    assert(r > 0 && b > 0);
    R += r;
    T += b;
    for (int k = 0; k < powers; k++)
      value[k] += betaF[r][k] + betaG[b][k];
  }
  int loss() const {
    assert(R <= q && T <= q);
    int c = 0;
    for (int k = 0; k < powers; k++)
      c = min(c, value[k] - betaF[R][k] - betaG[T][k] + 4);
    return max(c, -64 * N);
  }
};
int tighten(int n, const int *delta, int d, const int *a, const int *b,
            const int *w) {
  if (d < 2)
    return 0;
  int L[6][6] = {}, best = 0;
  for (int i = 0; i < d; i++)
    L[a[i]][b[i]] = L[b[i]][a[i]] = w[i];
  // Log-shape coordinates on a star use only the leaves.
  for (int i = 0; i < n; i++) {
    Shape g;
    int size = 0;
    for (int j = 0; j < n; j++)
      if (L[i][j]) {
        g.add(delta[j], L[i][j]);
        size++;
      }
    if (size >= 2)
      best = min(best, g.loss());
  }
  // Start with the heaviest triangle. Every added leaf contributes
  // one more independent log ratio.
  int start = 0, mask = 0;
  Shape g;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++)
      if (L[i][j])
        for (int k = 0; k < j; k++)
          if (L[i][k] && L[j][k]) {
            int s = L[i][j] + L[j][k] + L[k][i];
            if (s > start) {
              start = s;
              mask = (1 << i) | (1 << j) | (1 << k);
              g = Shape{};
              g.add(delta[i], L[i][j]);
              g.add(delta[j], L[j][k]);
              g.add(delta[k], L[k][i]);
            }
          }
  while (mask) {
    best = min(best, g.loss());
    int u = -1, r = 0;
    for (int i = 0; i < n; i++)
      if (!(mask >> i & 1))
        for (int j = 0; j < n; j++)
          if ((mask >> j & 1) && L[i][j] > r) {
            u = i;
            r = L[i][j];
          }
    if (u < 0)
      break;
    mask |= 1 << u;
    g.add(delta[u], r);
  }
#ifdef MESH_GEOMETRIC
  best = min(best, bl_gain(n, delta, d, a, b, w));
#endif
  return best;
}
