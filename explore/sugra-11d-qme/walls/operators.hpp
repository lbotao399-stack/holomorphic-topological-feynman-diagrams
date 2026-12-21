#pragma once
// Polarized operator on one closed two-form current, in a volume frame.
// Alternate one-forms and vectors, starting with either. Coefficients
// of b are Grassmann variables in ascending mode order.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>

using Row = std::array<int, 5>;
using Matrix = std::array<Row, 5>;
using Wide = std::int64_t;

constexpr int modulus = 1000003;
constexpr int modes = 19;

int reduce(Wide x) {
  int residue = int(x % modulus);
  return residue < 0 ? residue + modulus : residue;
}

#ifdef NDEBUG
#error Enable assertions
#endif

struct Wave {
  Row q, v;
  Matrix form() const {
    Matrix a;
    for (int k = 0; k < 5; ++k)
      for (int l = 0; l < 5; ++l)
        a[k][l] = q[k] * v[l] - q[l] * v[k];
    return a;
  }
};

inline int dot(const Row &x, const Row &y) {
  Wide value = 0;
  for (int i = 0; i < 5; ++i)
    value += Wide(x[i]) * y[i];
  return reduce(value);
}

inline Row momentum(Row p, const std::vector<Wave> &waves, unsigned mask) {
  for (unsigned m = mask; m; m &= m - 1) {
    const Row &x = waves[__builtin_ctz(m)].q;
    for (int k = 0; k < 5; ++k)
      p[k] += x[k];
  }
  return p;
}

inline std::vector<Row> chain(const Wave &input, const std::vector<Wave> &waves,
                              bool vector_input = false) {
  const int count = int(waves.size());
  assert(count <= modes);
  std::vector<Matrix> b;
  for (auto w : waves)
    b.push_back(w.form());
  const int end = 1 << count;
  std::vector<Row> data(end);
  data[0] = input.v;
  for (int mask = 0; mask < end; ++mask) {
    const Row &in = data[mask];
    Row r = momentum(input.q, waves, mask);
    const bool is_vector =
        bool(__builtin_parity(unsigned(mask))) != vector_input;
    Matrix d{};
    if (is_vector)
      assert(dot(r, in) == 0);
    else
      d = Wave{r, in}.form();
    for (int m = (end - 1) ^ mask; m; m &= m - 1) {
      int s = __builtin_ctz(unsigned(m));
      int sign = __builtin_parity(unsigned(mask & ((1 << s) - 1))) ? -1 : 1;
      Row &out = data[mask | (1 << s)];
      const Matrix &a = b[s];
      for (int k = 0; k < 5; ++k) {
        Wide v = 0;
        if (is_vector) {
          for (int l = 0; l < 5; ++l)
            v += Wide(a[k][l]) * in[l];
        } else {
          // (k,h,i,jj,l) is a positive cyclic ordering.
          int h = (k + 1) % 5, i = (k + 2) % 5, jj = (k + 3) % 5,
              l = (k + 4) % 5;
          v = Wide(a[h][i]) * d[jj][l] + Wide(a[jj][l]) * d[h][i] -
              Wide(a[h][jj]) * d[i][l] - Wide(a[i][l]) * d[h][jj] +
              Wide(a[h][l]) * d[i][jj] + Wide(a[i][jj]) * d[h][l];
        }
        out[k] = reduce(out[k] + sign * v);
      }
    }
  }
  return data;
}
