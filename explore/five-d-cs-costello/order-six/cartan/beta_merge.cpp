// Fully integral proposals and directed lower prices for a projective mesh.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
using namespace std;
using I = int64_t;
using U = uint64_t;
using Z = __int128_t;
using W = __uint128_t;
constexpr int N = 65536, spokes = 6, limit = 8192;
constexpr int periods = 112;
struct Edge {
  int from, to;
};
struct Term {
  U code;
  I coefficient;
};
int n, l[N], h[N], base, log_beta[8];
U inverse_variance[8], power[N];
Edge edge[17];

void readTable(const char *name) {
  ifstream tab(name);
  tab >> base;
  for (int a = 1; a <= 7; a++)
    tab >> log_beta[a] >> inverse_variance[a];
  for (int j = 0; j < N; j++)
    tab >> l[j] >> h[j] >> power[j];
  assert(tab);
}
int lg(W x, const int *t) {
  assert(x);
  int k = U(x >> 64) ? 127 - __builtin_clzll(U(x >> 64))
                     : 63 - __builtin_clzll(U(x));
  int j = int(k >= 16 ? x >> (k - 16) : x << (16 - k)) - N;
  assert(0 <= j && j < N);
  return k * N + t[j];
}
// Forward and reverse determinant recurrence on column subsets.
Z determinant(const int *c, Z *gradient) {
  int A[6][6] = {};
  for (int j = 0; j < n; j++) {
    auto [u, v] = edge[j];
    assert(0 < c[j] && c[j] <= limit);
    A[u][u] += c[j];
    if (v < 6) {
      A[v][v] += c[j];
      A[u][v] -= c[j];
      A[v][u] -= c[j];
    }
  }
  Z P[64] = {}, Q[64] = {}, G[6][6] = {};
  P[0] = 1;
  for (int s = 0; s < 63; s++) {
    int i = __builtin_popcount(s);
    for (int e = 63 ^ s; e; e &= e - 1) {
      int j = __builtin_ctz(e), b = s | (1 << j);
      int w = __builtin_parity(s >> j) ? -A[i][j] : A[i][j];
      P[b] += P[s] * w;
    }
  }
  assert(P[63] > 0);
  if (gradient) {
    Q[63] = 1;
    for (int s = 62; s >= 0; s--) {
      int i = __builtin_popcount(s);
      for (int e = 63 ^ s; e; e &= e - 1) {
        int j = __builtin_ctz(e), b = s | (1 << j);
        Z v = __builtin_parity(s >> j) ? -Q[b] : Q[b];
        Q[s] += A[i][j] * v;
        if (i <= j)
          G[i][j] += P[s] * v;
      }
    }
    assert(Q[0] == P[63]);
    Z test = 0;
    for (int i = 0; i < n; i++) {
      auto [a, b] = edge[i];
      gradient[i] = G[a][a] + (b < 6 ? G[b][b] - 2 * G[a][b] : 0);
      assert(gradient[i] > 0 && gradient[i] * c[i] < P[63]);
      test += gradient[i] * c[i];
    }
    assert(test == 6 * P[63]);
  }
  return P[63];
}
int price(U code, int steps) {
  int a[17], c[17], sum = 0;
  int start = base;
  U precision = 0;
  for (int i = 0; i < n; i++) {
    a[i] = 1 + (code & 7);
    code >>= 3;
    assert(a[i] <= 7);
    sum += a[i];
    start += log_beta[a[i]];
    precision += inverse_variance[a[i]];
    c[i] = 1024 * a[i] / (15 - 2 * a[i]);
  }
  assert(sum == 45 && !code && precision >= (1ULL << 30));
  start += (lg(precision, l) - 30 * N) / 2;
  int best = -1000 * N;
  for (int k = 0; k <= steps; k++) {
    Z d[17], D = determinant(c, k < steps ? d : nullptr);
    int p = start - (15 * lg(D, h) + 1) / 2;
    for (int i = 0; i < n; i++)
      p += a[i] * lg(c[i], l);
    best = max(p, best);
    if (k == steps)
      break;
    I candidate[17], top = 0;
    for (int i = 0; i < n; i++) {
      I u = I((D - d[i] * c[i]) * a[i] * 512 / ((15 - 2 * a[i]) * d[i]));
      assert(0 <= u && u < 1000000000);
      candidate[i] = 3 * u + 256 * c[i];
      top = max(top, candidate[i]);
    }
    for (int i = 0; i < n; i++)
      c[i] = max(1, int((limit * candidate[i] + top / 2) / top));
  }
  return best;
}
W evaluate(int v) {
  int j = (v % N + N) % N;
  int s = (v - j) / N + periods - 48;
  if (s < 0)
    return s <= -64 ? 0 : power[j] >> (-s);
  assert(s < 78);
  return W(power[j]) << s;
}
int main(int argc, char **argv) {
  assert(12 <= argc && argc <= 14);
  int steps = atoi(argv[2]);
  assert(0 <= steps && steps <= 32);
  readTable(argv[1]);
  n = 0;
  for (int i = 3; i < argc; i++) {
    int a = argv[i][0] - '0', b = argv[i][1] - '0';
    assert(0 <= a && a < b && b < 6);
    edge[n++] = {a, b};
  }
  for (int i = 0; i < 6; i++)
    edge[n++] = {i, 6};
  Term t;
  W out = 0;
  I rows = 0, zeros = 0;
  while (fread(&t, sizeof t, 1, stdin) == 1) {
    assert(t.coefficient != 0 && t.coefficient > INT64_MIN);
    if (t.coefficient > 0)
      continue;
    int v = price(t.code, steps);
    W y = evaluate(v);
    U b = U(-t.coefficient);
    assert((~W(0) - out) / b >= y);
    out += y * b;
    rows++;
    zeros += y == 0;
  }
  assert(feof(stdin) && !ferror(stdin));
  printf("%ld %ld %lu %lu\n", rows, zeros, U(out >> 64), U(out));
  return 0;
}
