// Geometric Brascamp-Lieb estimate on a log-star, with integer leverage.
using Z = __int128_t;
int ldet[4096], tail[q + 1], logi[q + 1];
void bl_tables(FILE *f) {
  assert(fread(ldet, sizeof(int), 4096, f) == 4096);
  for (int *p : {tail, logi})
    assert(fread(p, sizeof(int), q + 1, f) == q + 1);
  for (int i = 1; i <= q; i++) {
    assert(0 <= tail[i] && tail[i] < 8 * N);
    assert(0 <= logi[i] && logi[i] < 14 * N);
  }
  for (int y : ldet)
    assert(0 <= y && y <= N);
}
int log_det(Z x) {
  assert(x > 0);
  int b = u64(x >> 64) ? 127 - __builtin_clzll(u64(x >> 64))
                       : 63 - __builtin_clzll(u64(x));
  int j = (b >= 12 ? int(x >> (b - 12)) : int(x << (12 - b))) - 4096;
  return b * N + ldet[j];
}
int bl_gain(int n, const int *delta, int d, const int *a, const int *b,
            const int *w) {
  int H[7][7] = {}, id[6], weight[7], m = 0, D = 0, top = 0, sub = 0;
  for (int i = 0; i < n; i++)
    if (delta[i]) {
      id[i] = m;
      weight[m] = H[m][m] = delta[i];
      m++;
    }
  if (m <= 2)
    return 0;
  for (int k = 0; k < d; k++)
    if (w[k]) {
      int i = id[a[k]], j = id[b[k]];
      assert(0 <= i && i < j && j < m);
      D += w[k];
      for (int r : {i, j, m})
        for (int s : {i, j, m})
          H[r][s] += w[k];
    }
  weight[m] = D;
  for (int i = 0; i <= m; i++) {
    assert(0 < weight[i] && weight[i] <= q);
    top += logi[weight[i]];
    sub += tail[weight[i]] - 2;
  }
  int all = (2 << m) - 1;
  Z L[128] = {}, R[128] = {}, C[7][7] = {};
  L[0] = R[all] = 1;
  for (int s = 0; s < all; s++) {
    int i = __builtin_popcount(s);
    for (int z = all ^ s; z; z &= z - 1) {
      int j = __builtin_ctz(z);
      L[s | (1 << j)] += L[s] * (__builtin_parity(s >> j) ? -H[i][j] : H[i][j]);
    }
  }
  for (int s = all - 1; s >= 0; s--) {
    int i = __builtin_popcount(s);
    for (int z = all ^ s; z; z &= z - 1) {
      int j = __builtin_ctz(z);
      Z y = R[s | (1 << j)];
      if (__builtin_parity(s >> j))
        y = -y;
      R[s] += y * H[i][j];
      if (i <= j)
        C[i][j] += y * L[s];
    }
  }
  Z det = L[all], num = 0, den = 0;
  assert(det > 0 && det == R[0]);
  auto accumulate = [&](int t, Z r) {
    assert(r > 0 && r * t <= det);
    Z v = det / r;
    assert(v >= t && v <= q);
    Z x = t * r;
    num += x * tail[int(v)];
    den += x;
  };
  for (int i = 0; i < m; i++)
    accumulate(weight[i], C[i][i]);
  for (int k = 0; k < d; k++)
    if (w[k]) {
      int i = id[a[k]], j = id[b[k]];
      accumulate(w[k], C[i][i] + C[j][j] + C[m][m] +
                           2 * (C[i][j] + C[i][m] + C[j][m]));
    }
  assert(den == (m + 1) * det);
  return max(-64 * N, min(0, (top - log_det(det) + 1) / 2 +
                                 int((num + det - 1) / det) - sub));
}
