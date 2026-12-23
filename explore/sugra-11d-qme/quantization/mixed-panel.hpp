#pragma once
#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>
#if defined(__APPLE__) && !defined(MIXED_PANEL_PORTABLE)
#ifndef ACCELERATE_NEW_LAPACK
#define ACCELERATE_NEW_LAPACK
#endif
#include <Accelerate/Accelerate.h>
#elif defined(MIXED_PANEL_CBLAS)
#include <cblas.h>
#endif

namespace mixed_panel {
// A row-major product of residue matrices. All entries are nonnegative
// integers at most 1008. Each sum has at most 192 products, hence is
// strictly below 2^31 and exact in binary64.
inline void product(int m, int n, int k, const double *a, int stride,
                    const double *b, double *c) {
#if (defined(__APPLE__) && !defined(MIXED_PANEL_PORTABLE)) ||                  \
    defined(MIXED_PANEL_CBLAS)
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, n, k, 1., a, stride,
              b, n, 0., c, n);
#else
  std::fill(c, c + int64_t(m) * n, 0.);
  for (int i = 0; i < m; i++)
    for (int l = 0; l < k; l++) {
      double f = a[i * stride + l];
      for (int j = 0; j < n; j++)
        c[i * n + j] += f * b[l * n + j];
    }
#endif
}

// Destructive rank calculation on a row-major m by n matrix. Return
// the ordered column indices at which the rank of the prefix increases.
template <int prime>
std::vector<int> pivots(std::vector<uint16_t> &x, int m, int n) {
  using namespace std;
  static_assert(prime == 251 || prime == 1009);
  static_assert(numeric_limits<double>::digits >= 31);
  if (m < 0 || n < 0 || m > 10000000 || n > 10000000 ||
      int64_t(m) * n != int64_t(x.size()))
    throw invalid_argument("panel matrix shape");
  for (auto v : x)
    if (v >= prime)
      throw invalid_argument("panel matrix residue");
  if (!m || !n)
    return {};
  auto inverse = [](int z) {
    int a = 1;
    for (int k = prime - 2; k; k >>= 1) {
      if (k & 1)
        a = a * z % prime;
      z = z * z % prime;
    }
    return a;
  };
  constexpr int w = 192;
  vector<double> invs(w), lift(w * w), tail(w * n), fac(m * w), work(w * n);
  vector<int32_t> band(m * w);
  vector<int> cols;
  auto ptr = [&](int i) { return x.data() + int64_t(i) * n; };
  auto strip = [&](int i) { return band.data() + i * w; };
  int r = 0;
  for (int first = 0; first < n && r < m; first += w) {
    int last = min(first + w, n);
    // Eliminate in the current panel and record its row operations.
    // A row swap must carry the previous multipliers with it.
    int base = r;
    for (int i = r; i < m; i++)
      copy(ptr(i) + first, ptr(i) + last, strip(i));
    for (int col = 0; col < last - first && r < m; col++) {
      int pivot = r;
      while (pivot < m && strip(pivot)[col] % prime == 0)
        pivot++;
      if (pivot == m)
        continue;
      if (r != pivot) {
        swap_ranges(ptr(r) + last, ptr(r) + n, ptr(pivot) + last);
        swap_ranges(strip(r) + col, strip(r) + last - first,
                    strip(pivot) + col);
        swap_ranges(fac.data() + r * w, fac.data() + r * w + (r - base),
                    fac.data() + pivot * w);
      }
      int k = r - base;
      int a = inverse(strip(r)[col] % prime);
      invs[k] = a;
      for (int j = col; j < last - first; j++)
        strip(r)[j] = strip(r)[j] % prime * a % prime;
      for (int i = r + 1; i < m; i++) {
        int b = (prime - strip(i)[col] % prime) % prime;
        fac[i * w + k] = b;
        if (b)
          for (int j = col + 1; j < last - first; j++)
            strip(i)[j] += b * strip(r)[j];
      }
      cols.push_back(first + col);
      r++;
    }
    int width = r - base;
    if (!width || last == n || r == m)
      continue;
    // The normalized pivot tails satisfy
    // U_i = invs[i] * (X_i + sum_{j<i} fac[base+i,j] U_j).
    // Solve for U as a linear combination of the permuted X rows.
    fill(lift.begin(), lift.end(), 0);
    for (int i = 0; i < width; i++) {
      lift[i * w + i] = 1;
      for (int j = 0; j < i; j++)
        for (int k = 0; k <= j; k++)
          lift[i * w + k] += fac[(i + base) * w + j] * lift[j * w + k];
      for (int k = 0; k <= i; k++)
        lift[i * w + k] = int(lift[i * w + k]) % prime * int(invs[i]) % prime;
    }
    int d = n - last;
    for (int i = 0; i < width; i++)
      copy(ptr(i + base) + last, ptr(i + base) + n, work.data() + i * d);
    product(width, d, width, lift.data(), w, work.data(), tail.data());
    for (int i = 0; i < width * d; i++)
      tail[i] = int(tail[i]) % prime;
    for (int i = r; i < m; i += w) {
      int nb = min(w, m - i);
      product(nb, d, width, fac.data() + i * w, w, tail.data(), work.data());
      for (int u = 0; u < nb; u++)
        for (int j = 0; j < d; j++)
          ptr(i + u)[last + j] =
              (int(work[u * d + j]) + ptr(i + u)[last + j]) % prime;
    }
  }
  return cols;
}
} // namespace mixed_panel
