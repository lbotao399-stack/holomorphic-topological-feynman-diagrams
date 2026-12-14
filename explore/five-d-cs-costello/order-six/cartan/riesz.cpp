// Directed upper estimates by repeated Riesz convolution in R^15.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <utility>
using namespace std;
namespace riesz {
using i64 = int64_t;
using u64 = uint64_t;
using big = __uint128_t;
using Matrix = array<array<int, 7>, 7>;
constexpr int scale = 1024, q = scale * 15 / 2, N = 65536;
constexpr int fail = 1 << 28;
int low[q + 1], high[q + 1], logx[q + 1];
u64 mantissa[N];
big total = 0;
i64 calls[8], rep[8], quick, complete;
#ifdef MESH_AFFINITY
#include "affinity.hpp"
#endif
void init(const char *path) {
  FILE *file = fopen(path, "rb");
  assert(file);
  for (auto table : {low, high, logx})
    assert(fread(table, 4, q + 1, file) == q + 1);
  assert(fread(mantissa, 8, N, file) == N);
#ifdef MESH_AFFINITY
  shape_tables(file);
#endif
  assert(fgetc(file) == EOF);
  fclose(file);
  for (int i = 1; i <= q; i++) {
    assert(-20 * N < low[i] && low[i] <= high[i] && high[i] < 20 * N &&
           high[i] - low[i] <= 2);
    assert(-N <= logx[i] && logx[i] <= 24 * N);
  }
  for (auto x : mantissa)
    assert((1ULL << 48) <= x && x < (1ULL << 49));
}

// Conductance heuristics. The estimate is certified afterwards by the exact
// exponents.
constexpr int B = 1 << 22;
void eliminate(Matrix &g, int k, int v) {
  i64 total = 0;
  for (int i = 0; i < k; i++)
    total += g[i][v];
  assert(total > 0);
  for (int i = 0; i < k; i++)
    if (g[i][v])
      for (int j = 0; j < i; j++)
        if (g[j][v]) {
          i64 m = g[i][j] +
                  max(i64(1), (i64(g[i][v]) * g[j][v] + total / 2) / total);
          assert(m <= 42 * B);
          g[i][j] = g[j][i] = int(m);
        }
  for (int i = 0; i < k; i++)
    g[i][v] = g[v][i] = 0;
}
int effective(Matrix g, int a, int b) {
  for (int k = 0; k < 7; k++)
    if (k != a && k != b)
      eliminate(g, 7, k);
  return g[a][b];
}
struct Guess {
  Matrix g, d;
  Guess(const Matrix &A, int sweeps) : g(A), d({}) {
    for (int s = 0; s < sweeps; s++) {
      i64 maxw = 0;
      Matrix m = {};
      for (int i = 0; i < 7; i++)
        for (int j = 0; j < i; j++)
          if (A[i][j]) {
            i64 w = (i64(A[i][j]) * effective(g, i, j) + q / 2) / q;
            maxw = max(maxw, w);
            m[i][j] = int(w);
          }
      assert(maxw > 0);
      for (int i = 0; i < 7; i++)
        for (int j = 0; j < i; j++)
          if (A[i][j])
            g[j][i] = g[i][j] =
                max(8, int((i64(B) * m[i][j] + maxw / 2) / maxw));
    }
    for (int i = 0; i < 7; i++)
      for (int j = 0; j < i; j++)
        d[i][j] = d[j][i] = max(1, effective(g, i, j));
  }
  void step(int n, int v) {
    for (auto m : {&g, &d}) {
      swap((*m)[v], (*m)[n - 1]);
      for (int i = 0; i < n; i++)
        swap((*m)[i][v], (*m)[i][n - 1]);
    }
    eliminate(g, n, n - 1);
  }
};
struct Edge {
  int a, b, w;
};
// Candidate shortcut weights, integral in units 1/1024.
struct Split {
  int n, d, theta;
  int h[6];
  Edge edges[15];
  Matrix A;
  void prepare(const Matrix &L, int k, int v, int sum, const Guess *bias) {
    n = k - 1;
    theta = sum - q;
    A = L;
    swap(A[n], A[v]);
    for (int i = 0; i < k; i++)
      swap(A[i][n], A[i][v]);
    for (int i = 0; i < n; i++)
      h[i] = A[n][i];
    auto weight = [&](int i, int j) -> i64 {
      if (!bias)
        return i64(h[i]) * h[j];
      int a = (i == v ? n : i), b = (j == v ? n : j);
      auto &g = bias->g;
      return (i64(g[a][v]) * g[b][v]) / bias->d[a][b] + 1;
    };
    i64 pairs = 0;
    for (int i = 0; i < n; i++)
      if (h[i])
        for (int j = i + 1; j < n; j++)
          if (h[j])
            pairs += weight(i, j);

    assert(pairs > 0);
    d = 0;
    big z = pairs / 2;
    for (int i = 0; i < n; i++)
      if (h[i])
        for (int j = i + 1; j < n; j++)
          if (h[j]) {
            z += big(theta) * weight(i, j);
            edges[d++] = {i, j, int(z / pairs)};
            z %= pairs;
          }
  }
  int value(Matrix &M) const {
    M = A;
    int delta[6], sum = 0;
    for (int i = 0; i < n; i++)
      delta[i] = h[i];
    int c = high[theta] - low[q - theta] - logx[theta] + 2;
    for (int i = 0; i < d; i++) {
      auto [a, b, w] = edges[i];
      if (w < 0 || w >= q - M[a][b])
        return fail;
      M[b][a] = M[a][b] += w;
      delta[a] -= w;
      delta[b] -= w;
      sum += w;
      c += logx[w];
    }
    if (sum != theta)
      return fail;
    for (int i = 0; i < n; i++)
      if (h[i]) {
        if (delta[i] <= 0)
          return fail;
        c += high[delta[i]] - low[h[i]];
      }
#ifdef MESH_AFFINITY
    int u[15], v[15], t[15];
    for (int i = 0; i < d; i++) {
      u[i] = edges[i].a;
      v[i] = edges[i].b;
      t[i] = edges[i].w;
    }
    c += tighten(n, delta, d, u, v, t);
#endif
    return c;
  }
  // Move surplus from a saturated cut to its complement.
  bool repair(int margin) {
    int masks[70], caps[70], s = 0;
    for (int a = 0; a < n; a++)
      if (h[a]) {
        int mask = 0;
        for (int i = 0; i < d; i++)
          if (edges[i].a == a || edges[i].b == a)
            mask |= 1 << i;
        masks[s] = mask;
        caps[s++] = h[a] - margin;
      }
    for (int m = 1; m < (1 << n) - 1; m++) {
      int r = __builtin_popcount(m);
      if (r < 2)
        continue;
      int lim = q * (r - 1), mask = 0;
      for (int a = 0; a < n; a++)
        if ((m >> a) & 1)
          for (int b = 0; b < a; b++)
            if ((m >> b) & 1)
              lim -= A[a][b];
      for (int i = 0; i < d; i++)
        if (((m >> edges[i].a) & (m >> edges[i].b)) & 1)
          mask |= 1 << i;
      if (!mask || lim > theta + margin)
        continue;
      masks[s] = mask;
      caps[s++] = lim - margin;
    }
    for (int iter = 0; iter < 50; iter++) {
      bool ok = true;
      for (int c = 0; c < s; c++) {
        int mask = masks[c], u = 0;
        for (int i = 0; i < d; i++)
          if (mask >> i & 1)
            u += edges[i].w;
        if (u <= caps[c])
          continue;
        int loss = u - caps[c];
        ok = false;
        int k = d - __builtin_popcount(mask);
        if (k == 0 || loss > u)
          return false;
        int z = 0, r = 0;
        for (int i = 0; i < d; i++) {
          auto &w = edges[i].w;
          if (mask >> i & 1) {
            z += w * loss;
            w -= z / u;
            z %= u;
          } else {
            r += loss;
            w += r / k;
            r %= k;
          }
        }
      }
      if (ok)
        return true;
    }
    return false;
  }
};
int estimate(const Matrix &L, int n, bool rescue, const Guess *bias = nullptr,
             bool best = false) {
  calls[n]++;
  if (n == 3) {
    int ans = 0;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < i; j++) {
        int a = L[i][j];
        if (a <= 0 || a >= q)
          return fail;
        ans += high[q - a] - low[a];
      }
    return ans;
  }
  pair<int, int> pick[7];
  int d = 0;
  for (int i = 0; i < n; i++) {
    int sum = 0;
    for (int j = 0; j < n; j++)
      sum += L[i][j];
    if (sum <= q)
      return fail;
    if (sum < 2 * q)
      pick[d++] = {sum, i};
  }
  sort(pick, pick + d);
  int mx = fail;
  for (int pass = 0; pass <= (rescue ? 2 : 0); pass++)
    for (int i = 0; i < d; i++) {
      auto [sum, v] = pick[i];
      Split x;
      x.prepare(L, n, v, sum, bias);
      if (pass) {
        rep[n]++;
        if (!x.repair(pass == 1 ? 64 : 1))
          continue;
      }
      Matrix A;
      int p = x.value(A);
      if (p == fail)
        continue;
      int t;
      if (bias) {
        Guess y = *bias;
        y.step(n, v);
        t = estimate(A, n - 1, rescue, &y, best);
      } else
        t = estimate(A, n - 1, rescue, nullptr, best);
      if (t != fail) {
        mx = min(mx, p + t);
        if (!best)
          return mx;
      }
    }
  return mx;
}
bool add(Matrix &A, i64 c) {
  assert(c > 0);
  int x = -low[q], sum = 0;
  for (int i = 0; i < 7; i++)
    for (int j = 0; j < i; j++) {
      int a = A[i][j];
      assert(0 <= a && a < q);
      sum += a;
      x += high[a];
    }
  assert(sum == 6 * q);
  int p = estimate(A, 7, false);
  if (p == fail)
    p = estimate(A, 7, true);
  if (p == fail || p + x + (64 - __builtin_clzll(c)) * N >= -26 * N) {
    quick++;
    Guess y(A, 7);
    p = min(p, estimate(A, 7, false, &y, false));
    if (p == fail || p + x + (64 - __builtin_clzll(c)) * N >= -27 * N) {
      complete++;
      Guess z(A, 40);
      p = min(p, estimate(A, 7, false, &z, true));
    }
  }
  if (p == fail)
    return false;

  int y = x + p;
  int r = (y % N + N) % N;
  int shift = (y - r) / N + 96 - 48;
  big b = big(c) * mantissa[r];
  if (shift < 0)
    b = ((b - 1) >> min(127, -shift)) + 1;
  else {
    assert(shift < 120 && b < (big(1) << (120 - shift)));
    b <<= shift;
  }
  total += b;
  assert(total < (big(1) << 120));
  return true;
}
void report() {
  printf("%ld %ld %llu %llu\n", quick, complete,
         (unsigned long long)(total >> 64), (unsigned long long)total);
  for (int i = 3; i <= 7; i++)
    fprintf(stderr, " %ld(%ld)", calls[i], rep[i]);
  fprintf(stderr, "\n");
}
} // namespace riesz
