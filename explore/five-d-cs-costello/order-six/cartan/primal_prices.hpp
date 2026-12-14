
// A first trivalent deletion before entering a seven-vertex network.
namespace riesz {
int first(int (&a)[12], const Trial &t, const int (&edges)[12][2], int mode) {
  int price = -low[q], total = 0;
  int weight[12], g[12], sv[8] = {}, nb[8] = {};
  pair<int, int> ord[8];
  for (int i = 0; i < 12; i++) {
    int x = weight[i] = q - a[i] * (scale / 2);
    g[i] = B / max(t.t[i], 1);
    assert(x > 0 && x < q);
    price += high[x];
    total += x;
    for (int u : edges[i]) {
      sv[u] += x;
      nb[u]++;
    }
  }
  assert(total == 7 * q);
  for (int v = 0; v < 8; v++) {
    assert(nb[v] == 3 && sv[v] > q);
    ord[v] = {sv[v] == 2 * q ? 0 : sv[v], v};
  }
  sort(ord, ord + 8);
  for (auto [sum, v] : ord) {
    if (sum > 2 * q)
      continue;
    int map[8];
    fill(begin(map), end(map), -1);
    int h[3], w[3], j = 0;
    for (int i = 0; i < 12; i++) {
      auto [u, z] = edges[i];
      if (u == v || z == v) {
        h[j] = weight[i];
        w[j] = g[i];
        map[u ^ z ^ v] = j++;
      }
    }
    assert(j == 3);
    for (int i = 0; i < 8; i++)
      if (i != v && map[i] < 0)
        map[i] = j++;
    assert(j == 7);
    Matrix M = {}, A = {};
    for (int i = 0; i < 12; i++) {
      int u = map[edges[i][0]], z = map[edges[i][1]];
      if (min(u, z) < 0)
        continue;
      M[u][z] = M[z][u] = weight[i];
      A[u][z] = A[z][u] = g[i];
    }
    i64 cc = w[0] + w[1] + w[2];
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < i; j++) {
        A[i][j] += max<i64>(1, (i64(w[i]) * w[j] + cc / 2) / cc);
        A[j][i] = A[i][j];
      }
    Guess y(A, 0);
    int p = 0;
    if (!sum) {
      for (int i = 0; i < 3; i++) {
        int x = (i + 1) % 3, z = (i + 2) % 3;
        M[x][z] += q - h[i];
        M[z][x] = M[x][z];
        assert(M[x][z] < q);
        p += high[q - h[i]] - low[h[i]];
      }
    } else {
      Split s;
      s.A = M;
      s.n = 3;
      s.theta = sum - q;
      s.d = 3;
      i64 pairs = 0, b[3];
      for (int i = 0; i < 3; i++) {
        s.h[i] = h[i];
        int x = (i + 1) % 3, z = (i + 2) % 3;
        pairs += b[i] = i64(w[x]) * w[z] / y.d[x][z] + 1;
      }
      big m = pairs / 2;
      for (int i = 0; i < 3; i++) {
        m += big(s.theta) * b[i];
        int x = (i + 1) % 3, z = (i + 2) % 3;
        s.edges[i] = {min(x, z), max(x, z), int(m / pairs)};
        m %= pairs;
      }
      p = s.value(M);
      if (p == fail)
        continue;
    }
    int b = estimate(M, 7, false, &y, false);
    if (b == fail)
      b = estimate(M, 7, true);
    if (b != fail)
      return price + p + b;
  }
  return fail;
}
} // namespace riesz
