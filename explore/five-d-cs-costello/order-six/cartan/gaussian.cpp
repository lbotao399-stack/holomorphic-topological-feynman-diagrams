// Integer lower certificates from arbitrary trial Gaussian means and
// covariances.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <vector>

using I = int64_t;
using U = uint64_t;
using W = __uint128_t;
using Set = std::array<int, 5>;
std::vector<Set> bases;
constexpr int S = 4096;
constexpr int shift = 1024;
constexpr I exponent_unit = 3375LL * S * S / shift;
constexpr int top = 20 * shift;
constexpr int bottom = -2 * shift;
U upper[top - bottom + 1];
mpz_class scale_num, scale_den;
int C[5][12];

struct Trial {
  int t[12], B[11][11]{}, d[11];
};

// This part only suggests trial points. No floating-point number enters
// the certificate after the integer t,B,d have been chosen.
template <int n> bool inverse(double (&a)[n][n], double (&q)[n][n]) {
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      q[i][j] = i == j;
  for (int i = 0; i < n; ++i) {
    if (!(a[i][i] > 0))
      return false;
    double z = 1 / a[i][i];
    for (int j = i; j < n; ++j)
      a[i][j] *= z;
    for (int j = 0; j < n; ++j)
      q[i][j] *= z;
    for (int k = 0; k < n; ++k)
      if (k != i) {
        double u = a[k][i];
        for (int j = i; j < n; ++j)
          a[k][j] -= u * a[i][j];
        for (int j = 0; j < n; ++j)
          q[k][j] -= u * q[i][j];
      }
  }
  return true;
}
template <typename T> T quad(const Set &c, T z, T (&u)[12], T (&v)[12][12]) {
  auto [a, b, d, e, f] = c;
  return z + u[a] + u[b] + u[d] + u[e] + u[f] + v[a][b] + v[a][d] + v[a][e] +
         v[a][f] + v[b][d] + v[b][e] + v[b][f] + v[d][e] + v[d][f] + v[e][f];
}
bool propose(int (&a)[12], Trial &out) {
  double t[12], b[12], R[11][11], det = 0;
  for (int i = 0; i < 12; ++i) {
    b[i] = a[i] / 15.;
    t[i] = a[i] / double(15 - a[i]);
  }
  for (int step = 0; step < 13; ++step) {
    double G[5][5]{}, F[5][5], V[12][5]{};
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        for (int l = 0; l < 12; ++l)
          G[i][j] += C[i][l] * C[j][l] * t[l];
    if (!inverse(G, F))
      return false;
    for (int i = 0; i < 11; ++i)
      for (int j = 0; j < 5; ++j)
        for (int k = 0; k < 5; ++k)
          V[i][j] += C[k][i] * F[k][j];
    double L[11][11], p[11];
    for (int i = 0; i < 11; ++i)
      for (int j = 0; j <= i; ++j) {
        double u = 0;
        for (int k = 0; k < 5; ++k)
          u += V[i][k] * C[k][j];
        L[i][j] = L[j][i] = -t[i] * t[j] * u * u;
        if (i == j) {
          p[i] = t[i] * u;
          L[i][j] += p[i];
        }
      }
    if (!inverse(L, R))
      return false;
    double error = 0;
    for (int i = 0; i < 11; ++i)
      error = std::max(error, std::abs(b[i] - p[i]));
    if (error < 1e-10 || step == 12)
      break;
    for (int i = 0; i < 11; ++i) {
      double z = 0;
      for (int j = 0; j < 11; ++j)
        z += R[i][j] * (b[j] - p[j]);
      z = std::clamp(z, -1., 1.);
      double h = 1;
      for (int k = 16; k > 0; --k)
        h = 1 + h * z / k;
      t[i] *= h;
    }
  }
  double A[11][11]{}, g[12]{}, u[12]{}, v[12][12]{}, z = 0;
  for (int i = 0; i < 11; ++i) {
    for (int j = 0; j < 11; ++j) {
      z += R[i][j] * b[i] * b[j];
      u[i] -= 2 * R[i][j] * b[j];
      v[i][j] = 2 * R[i][j];
    }
    u[i] += R[i][i];
    for (int j = 0; j <= i; ++j) {
      double s = R[i][j];
      for (int k = 0; k < j; ++k)
        s -= A[i][k] * A[j][k];
      A[i][j] = i == j ? std::sqrt(s) : s / A[j][j];
      if (!(std::abs(A[i][j]) < 64))
        return false;
      out.B[i][j] = int(std::round(S * A[i][j]));
    }
    if (out.B[i][i] <= 0)
      return false;
  }
  for (const Set &c : bases) {
    double w = 1;
    for (int i : c)
      w *= t[i];
    det += w;
    double q = w * quad(c, z, u, v);
    for (int i : c)
      g[i] += q;
  }
  for (int i = 0; i < 11; ++i) {
    double d = 0;
    for (int j = 0; j < 11; ++j)
      d += R[i][j] * (g[j] / det - 11 * b[j]);
    if (!(std::abs(d) < 128))
      return false;
    out.d[i] = int(std::round(S * d));
  }
  double mx = *std::max_element(t, t + 12);
  for (int i = 0; i < 12; ++i) {
    double val = t[i] / mx;
    if (!(val > 0 && val <= 1))
      return false;
    out.t[i] = std::max(1, int(std::round(8192 * val)));
  }
  return true;
}

mpz_class power(U a, int n) {
  mpz_class v;
  mpz_ui_pow_ui(v.get_mpz_t(), a, n);
  return v;
}

// From here to the integer floor only exact integer operations are used.
bool verify(int (&a)[12], U coeff, const Trial &trial, mpz_class &total) {
  const auto &B = trial.B;
  const auto &d = trial.d;
  const auto &t = trial.t;
  I u[12]{}, v[12][12]{}, z = 0;
  for (int k = 0; k < 12; ++k)
    assert(1 <= t[k] && t[k] <= 8192 && 2 <= a[k] && a[k] <= 13);
  for (int i = 0; i < 11; ++i) {
    assert(B[i][i] > 0 && std::abs(d[i]) <= 128 * S);
    for (int j = 0; j < 11; ++j)
      assert(std::abs(B[i][j]) <= 64 * S && (j <= i || !B[i][j]));
  }
  for (int i = 0; i < 11; ++i) {
    z += 15LL * S * d[i] * a[i];
    u[i] -= 225LL * S * d[i];
    for (int j = 0; j < 11; ++j) {
      I r = 0;
      for (int k = 0; k <= std::min(i, j); ++k)
        r += I(B[i][k]) * B[j][k];
      z += r * a[i] * a[j];
      u[i] -= 30 * r * a[j];
      if (i == j)
        u[i] += 225 * r;
      v[i][j] = 450 * r;
    }
  }
  W den = 0;
  for (const Set &c : bases) {
    I raw = quad(c, z, u, v);
    I idx = raw / exponent_unit + (raw % exponent_unit > 0);
    if (idx > top)
      return false;
    U ef = upper[std::max<I>(idx, bottom) - bottom];
    W val = ef;
    for (int i : c)
      val *= t[i];
    den += val;
  }
  mpz_class y = U(den >> 64);
  y <<= 64;
  y += U(den);
  assert(y > 0);
  mpz_class num = scale_num * coeff * coeff;
  for (int i = 0; i < 12; ++i)
    num *= power(t[i], a[i]);
  for (int i = 0; i < 11; ++i)
    num *= U(B[i][i]) * B[i][i];
  mpz_class div;
  mpz_pow_ui(div.get_mpz_t(), y.get_mpz_t(), 15);
  mpz_class q = num / (scale_den * div);
  total += sqrt(q);
  return true;
}

int main(int argc, char **argv) {
  assert(argc == 2);
  int n, section, mark[12];
  std::cin >> n >> section;
  assert(n == 336 || n == 384);
  bases.resize(n);
  for (auto &s : bases)
    for (int &i : s)
      std::cin >> i;
  for (auto &r : C)
    for (int &i : r)
      std::cin >> i;
  for (int &i : mark)
    std::cin >> i;
  std::cin >> scale_num >> scale_den;
  assert(std::cin);
  upper[-bottom] = U(1) << 24;
  for (int i = -bottom + 1; i <= top - bottom; ++i)
    upper[i] =
        (W(upper[i - 1]) * (2 * shift + 1) + (2 * shift - 2)) / (2 * shift - 1);
  for (int i = -bottom - 1; i >= 0; --i)
    upper[i] = (upper[i + 1] * shift + shift) / (shift + 1);
  assert(upper[top - bottom] < (U(1) << 53));
  std::vector<std::pair<int, U>> records;
  std::ifstream stream(argv[1], std::ios::binary);
  std::int32_t code;
  int64_t coefficient;
  while (stream.read((char *)&code, 4)) {
    stream.read((char *)&coefficient, 8);
    assert(stream && coefficient != 0 && 0 <= code && code < 48828125);
    records.emplace_back(code, std::abs(coefficient));
  }
  assert(stream.eof());
  mpz_class result = 0;
  int failed = 0;
#pragma omp parallel
  {
    mpz_class sum = 0;
    int bad = 0;
#pragma omp for schedule(dynamic, 256)
    for (size_t id = 0; id < records.size(); ++id) {
      auto [k, mass] = records[id];
      int e[12]{}, a[12], h = 22;
      for (int j = 0; j < 11; ++j) {
        e[j] = k % 5;
        h -= e[j];
        k /= 5;
      }
      e[11] = h;
      std::swap(e[section], e[11]);
      for (int j = 0; j < 12; ++j) {
        assert(0 <= e[j] && e[j] <= 4);
        a[j] = mark[j] + 2 * e[j];
      }
      Trial trial;
      if (!propose(a, trial) || !verify(a, mass, trial, sum))
        ++bad;
    }
#pragma omp critical
    {
      result += sum;
      failed += bad;
    }
  }
  std::cout << records.size() << " " << failed << " " << result << "\n";
}
