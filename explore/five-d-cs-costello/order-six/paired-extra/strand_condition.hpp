// Directed first and second moments on the surviving part of a bypass.
namespace condition {
constexpr int scale = 1000000;
int (*matrix)[7] = nullptr;
long long gain, active;
struct Table {
  int w[64][64];
};
Table t[2048];
int lookup[1710][1710];
void init() {
  int n;
  assert(scanf("%d", &n) == 1 && n > 0 && 2 * n < 2048);
  for (int i = 1; i <= n; ++i) {
    int x, y, l;
    assert(scanf("%d%d%d", &x, &y, &l) == 3);
    assert(x > 0 && x < (1 << 21) && y > 0 && y < (1 << 21));
    int a = mapping[x], b = mapping[y];
    assert(a && b && odds[a][b]);
    assert(!lookup[a][b] && l > 0);
    lookup[a][b] = 2 * i - 1;
    if (a != b)
      lookup[b][a] = 2 * i;
    for (int j = 0; j < l; j++) {
      int u, v, p;
      assert(scanf("%d%d%d", &u, &v, &p) == 3);
      assert(u >= 0 && u < 64 && v >= 0 && v < 64 && p > 0 && p <= scale);
      for (int h : {u, (u >> 3) | ((u & 7) << 3)})
        for (int k : {v, (v >> 3) | ((v & 7) << 3)}) {
          t[2 * i - 1].w[h][k] = p;
          t[2 * i].w[k][h] = p;
        }
    }
  }
}
struct Roles {
  int label[7] = {}, active[8] = {}, n = 0, idx;
  Roles(const Simplex &s, Bits upper, Bits lower) {
    Bits main = 0;
    for (Bits m = upper; m; m &= m - 1)
      main |= s.leg[bit(m)];
    for (Bits m = lower; m; m &= m - 1)
      for (Bits p = s.leg[bit(m)]; p; p &= p - 1)
        label[bit(p)]++;
    Bits code = 0, seen = 0;
    for (int i = 0; i < 7; i++) {
      int &v = label[i];
      if (!v && !(main >> i & 1))
        v = 7;
      if (!(seen >> v & 1)) {
        seen |= 1u << v;
        active[n++] = v;
      }
      if (v != 7)
        code += 1u << (3 * v);
    }
    idx = mapping[code];
    assert(idx);
  }
};
void update(const Simplex &a, const Simplex &b, Clique c, int top, int prior) {
  Roles r(a, c.x, c.y), s(b, c.y, c.x);
  int k = lookup[r.idx][s.idx];
  assert(k);
  const auto &w = t[k].w;
  assert(w[63][63] == scale - top);
  long long m = 0, v = 0;
  int D[8][8] = {}, row[7][8] = {}, col[7][8] = {};
  for (int i = 0; i < 7; ++i)
    for (int j = 0; j < 7; ++j) {
      int x = r.label[i], y = s.label[j], c = matrix[i][j];
      D[x][y] += c;
      row[i][y] += c;
      col[j][x] += c;
      m += 1LL * c * w[x + 56][y + 56];
      v += 1LL * c * c * w[x * 9][y * 9];
    }
  if (m <= 1568)
    return;
  for (int i = 0; i < 7; i++) {
    int x = r.label[i] * 9, y = s.label[i] * 9;
    for (int j = 0; j < s.n; j++)
      for (int k = 0; k < s.n; k++) {
        int h = s.active[j], l = s.active[k];
        v += 1LL * row[i][h] * row[i][l] * w[x][h + 8 * l];
      }
    for (int j = 0; j < r.n; j++)
      for (int k = 0; k < r.n; k++) {
        int h = r.active[j], l = r.active[k];
        v += 1LL * col[i][h] * col[i][l] * w[h + 8 * l][y];
      }
  }
  for (int i = 0; i < r.n; i++)
    for (int k = 0; k < r.n; k++) {
      int x = r.active[i], z = r.active[k];
      const auto &W = w[x + 8 * z];
      for (int j = 0; j < s.n; j++)
        for (int l = 0; l < s.n; l++) {
          int y = s.active[j], u = s.active[l];
          assert(W[y + 8 * u]);
          v += 1LL * D[x][y] * D[z][u] * W[y + 8 * u];
        }
    }
  m -= 1568;
  v += 1605632;
  assert(v > 0);
  __int128 num = __int128(m) * m * 64;
  int extra = int(num / (49 * v));
  assert(extra >= 0 && extra <= scale - top);
  if (top + extra > prior) {
    gain += top + extra - prior;
    active++;
  }
}
} // namespace condition
