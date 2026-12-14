// Whole-region conditional Jensen bounds. The extremizing section is
// chosen per monomial by comparing squared rational bounds.
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>

using U = std::uint64_t;
using Wide = __uint128_t;
using Integer = __int128_t;
constexpr U modulus = (U(1) << 61) - 1;
constexpr long L = 360360;
constexpr U weight = 8649755859375; // 15^11

U residue(Wide x) {
  x = (x & modulus) + (x >> 61);
  x = (x & modulus) + (x >> 61);
  return U(x >= modulus ? x - modulus : x);
}

mpz_class power(U base, unsigned n) {
  mpz_class y;
  mpz_ui_pow_ui(y.get_mpz_t(), base, n);
  return y;
}

Integer minor4(long M[5][5], int i, int j) {
  int r[4], c[4];
  for (int t = 0; t < 4; ++t) {
    r[t] = t + (t >= i);
    c[t] = t + (t >= j);
  }
  Integer z = 0;
  for (int s = 0; s < 4; ++s)
    for (int t = s + 1; t < 4; ++t) {
      int a = s ? 0 : (t == 1 ? 2 : 1);
      int b = 6 - a - s - t;
      long u = M[r[0]][c[s]] * M[r[1]][c[t]] -
               M[r[1]][c[s]] * M[r[0]][c[t]];
      long v = M[r[2]][c[a]] * M[r[3]][c[b]] -
               M[r[3]][c[a]] * M[r[2]][c[b]];
      z += (s + t) % 2 ? Integer(u) * v : -Integer(u) * v;
    }
  return (i + j) % 2 ? -z : z;
}

int main(int argc, char **argv) {
  assert(argc == 2);
  int C[5][12], mark[12];
  U beta[14]{}, inv;
  for (int &v : mark)
    std::cin >> v;
  for (auto &row : C)
    for (int &v : row)
      std::cin >> v;
  for (int i = 2; i <= 13; ++i)
    std::cin >> beta[i];
  std::cin >> inv;
  assert(std::cin);
  Wide test = 1;
  for (int i = 0; i < 5; ++i)
    test *= L;
  assert(residue(Wide(inv) * residue(test)) == 1);
  const mpz_class scale = power(10, 96) * power(weight, 15);
  mpz_class joint = 0, integrated = 0, floor48 = 0;
  int counts[12]{};
  std::ifstream file(argv[1], std::ios::binary);
  std::int32_t code;
  std::int64_t coeff;
  while (file.read((char *)&code, 4)) {
    file.read((char *)&coeff, 8);
    assert(file && coeff < 0);
    int a[12], omitted = 22;
    long M[5][5]{}, w[12];
    U product = 1;
    mpz_class mass = long(-coeff);
    for (int i = 0; i < 12; ++i) {
      int e = i == 11 ? omitted : code % 5;
      omitted -= e;
      code /= 5;
      a[i] = mark[i] + 2 * e;
      assert(2 <= a[i] && a[i] <= 13);
      mass *= beta[a[i]];
      product *= 15 - a[i];
      w[i] = L * a[i] / (15 - a[i]);
      for (int j = 0; j < 5; ++j)
        if (C[j][i])
          for (int k = 0; k < 5; ++k)
            M[j][k] += C[j][i] * C[k][i] * w[i];
    }
    Integer A[5][5], det = 0;
    for (int i = 0; i < 5; ++i)
      for (int j = i; j < 5; ++j)
        A[i][j] = A[j][i] = minor4(M, i, j);
    for (int j = 0; j < 5; ++j)
      det += M[0][j] * A[j][0];
    assert(det > 0);
    Integer check = 0;
    int best = -1;
    mpz_class least;
    for (int i = 0; i < 12; ++i) {
      Integer z = 0;
      for (int j = 0; j < 5; ++j)
        if (C[j][i])
          for (int k = 0; k < 5; ++k)
            z += A[j][k] * C[j][i] * C[k][i];
      check += w[i] * z;
      Integer setting = det + (L - w[i]) * z;
      assert(setting > 0);
      U Y = residue(Wide(residue(Wide(residue(setting)) * inv)) *
                    (product / (15 - a[i])));
      assert(Y > 0 && Y < weight);
      if (i == 11) {
        mpz_class m = mass / beta[a[i]];
        joint += m;
        integrated += m * Y;
      }
      mpz_class value = power(Y, 15) * (beta[a[i]] * beta[a[i]]);
      if (best < 0 || value < least) {
        best = i;
        least = value;
      }
    }
    assert(check == 5 * det);
    ++counts[best];
    mpz_class q = (scale * mass * mass) / least;
    floor48 += sqrt(q);
  }
  assert(file.eof());
  std::cout << joint << " " << integrated << " " << floor48 << "\n";
  for (int n : counts)
    std::cout << n << " ";
  std::cout << "\n";
}
