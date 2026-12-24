#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <random>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
#if defined(__ARM_FEATURE_DOTPROD)
#include <arm_neon.h>
#endif
using namespace std;
using u = uint8_t;
const int P = 251;
u inv[P];
void add(u *x, const u *y, int n, int a) {
  for (int i = 0; i < n; i++)
    x[i] = (x[i] + a * y[i]) % P;
}
struct Mat {
  int n, m, pitch;
  vector<u> mem;
  Mat(int n, int m)
      : n(n), m(m), pitch((m + 15) & ~15), mem((size_t)((n + 3) & ~3) * pitch) {
  }
  u *operator[](int i) { return mem.data() + (size_t)i * pitch; }
};
void schur(Mat &M, int i, int j, Mat &L, int k) {
  // Subtract L times the pivot rows from the unprocessed rectangle.
  int n = M.n - i - k;
  const int r = (k + 15) & ~15;
#if defined(__ARM_FEATURE_DOTPROD)
  vector<u> block(16 * r);
  for (int b = j; b < M.m; b += 16) {
    int w = min(M.m - b, 16);
    for (int t = 0; t < k; t++)
      for (int h = 0; h < w; h++)
        block[16 * (t / 4) * 4 + h * 4 + t % 4] = M[i + t][b + h];
    for (int a = 0; a < n; a++) {
      uint32x4_t z0 = {}, z1 = {}, z2 = {}, z3 = {};
      for (int t = 0; t < r; t += 16) {
        auto f = vld1q_u8(L[a] + t);
        auto ptr = block.data() + 16 * t;
#define DOT(l)                                                                 \
  z0 = vdotq_laneq_u32(z0, vld1q_u8(ptr + 64 * l), f, l);                      \
  z1 = vdotq_laneq_u32(z1, vld1q_u8(ptr + 64 * l + 16), f, l);                 \
  z2 = vdotq_laneq_u32(z2, vld1q_u8(ptr + 64 * l + 32), f, l);                 \
  z3 = vdotq_laneq_u32(z3, vld1q_u8(ptr + 64 * l + 48), f, l);
        DOT(0) DOT(1) DOT(2) DOT(3)
#undef DOT
      }
      uint32_t z[16];
      vst1q_u32(z, z0);
      vst1q_u32(z + 4, z1);
      vst1q_u32(z + 8, z2);
      vst1q_u32(z + 12, z3);
      u *x = M[i + k + a] + b;
      for (int h = 0; h < w; h++)
        x[h] = (x[h] + P * 32768 - z[h]) % P;
    }
  }
#else
  (void)r;
  for (int a = 0; a < n; a++)
    for (int t = 0; t < k; t++)
      add(M[i + k + a] + j, M[i + t] + j, M.m - j, P - L[a][t]);
#endif
}
// Pivot on 128 columns at a time. The bottom-right update is
// M22 - M21 times inverse(M11) times M12 on the pivot columns.
int solve(Mat &M) {
  int rank = 0;
  const int s = 128;
  for (int j = 0; j < M.m; j += s) {
    int w = min(M.m - j, s);
    Mat B(M.n - rank, w);
    for (int i = 0; i < B.n; i++)
      copy_n(M[i + rank] + j, w, B[i]);
    int k = 0;
    vector<int> piv;
    for (int c = 0; c < w; c++) {
      int i = k;
      while (i < B.n && !B[i][c])
        i++;
      if (i == B.n)
        continue;
      if (i != k) {
        swap_ranges(B[i], B[i] + w, B[k]);
        swap_ranges(M[rank + i] + j, M[rank + i] + M.m, M[rank + k] + j);
      }
      piv.push_back(c);
      auto d = inv[B[k][c]];
      for (int l = k + 1; l < B.n; l++)
        if (B[l][c])
          add(B[l] + c, B[k] + c, w - c, P - B[l][c] * d % P);
      k++;
    }
    if (!k)
      continue;

    Mat T(k, 2 * k);
    for (int i = 0; i < k; i++) {
      T[i][k + i] = 1;
      for (int t = 0; t < k; t++)
        T[i][t] = M[rank + i][j + piv[t]];
    }
    for (int i = 0; i < k; i++) {
      assert(T[i][i]);
      int d = inv[T[i][i]];
      for (int l = i; l < 2 * k; l++)
        T[i][l] = T[i][l] * d % P;
      for (int t = 0; t < k; t++)
        if (t != i && T[t][i])
          add(T[t] + i, T[i] + i, 2 * k - i, P - T[t][i]);
    }
    Mat L(B.n - k, k);
    for (int a = 0; a < L.n; a++)
      for (int t = 0; t < k; t++)
        add(L[a], T[t] + k, k, M[rank + k + a][j + piv[t]]);
    schur(M, rank, j + w, L, k);
    rank += k;
  }
  return rank;
}
int main() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  Mat test(261, 269);
  for (int i = 0; i < 261; i++)
    for (int j = 0; j < 269; j++)
      test[i][j] = ((i % 173) == (j % 173)) ? 1 : 0;
  assert(solve(test) == 173);
  int n, m, t, r;
  assert(scanf("%d %d %d %d", &n, &m, &t, &r) == 4 && getchar() == '\n');
  assert(n > 0 && n < 50000 && m > 0 && m < 60000 && t >= r && t < 25000);
  // Compose the full matrix on the right by a deterministic sparse matrix.
  Mat M(n, t);
  mt19937 g(724);
  vector<u> row(m);
  vector<uint64_t> tmp(t);
  vector<pair<int, int>> links(m * 4);
  for (auto &[i, h] : links) {
    i = g() % t;
    h = g() % (P - 1) + 1;
  }
  for (int a = 0; a < n; a++) {
    assert(fread(row.data(), 1, m, stdin) == size_t(m));
    assert(*max_element(row.begin(), row.end()) < P);
    fill(tmp.begin(), tmp.end(), 0);
    for (int j = 0; j < m; j++)
      for (int k = 0; k < 4; k++) {
        auto [i, h] = links[4 * j + k];
        tmp[i] += h * row[j];
      }
    for (int i = 0; i < t; i++)
      M[a][i] = tmp[i] % P;
  }

  int value = solve(M);
  assert(value <= r);
  printf("%d\n", value);
}
