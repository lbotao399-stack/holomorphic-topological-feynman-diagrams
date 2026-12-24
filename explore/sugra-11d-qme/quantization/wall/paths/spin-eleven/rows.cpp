#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <unordered_map>
#include <vector>
using Row = std::array<uint16_t, 20>;
using i64 = int64_t;
struct Hash {
  size_t operator()(const Row &w) const {
    size_t z = 0;
    for (auto m : w)
      z = z * 1000003 + m;
    return z;
  }
};
using Basis = std::unordered_map<Row, int, Hash>;
struct Action {
  int count, P, dim;
  const int *odd, *conv;
  int edit(Row &w, int at, int value) const {
    int a = at, s = 1;
    while (a && w[a - 1] > value) {
      if (odd[value >> 5] && odd[w[a - 1] >> 5])
        s = -s;
      w[a] = w[a - 1];
      --a;
    }
    while (a + 1 < count && w[a + 1] < value) {
      if (odd[value >> 5] && odd[w[a + 1] >> 5])
        s = -s;
      w[a] = w[a + 1];
      ++a;
    }
    if (odd[value >> 5] &&
        ((a && w[a - 1] == value) || (a + 1 < count && w[a + 1] == value)))
      return 0;
    w[a] = value;
    return s;
  }
  void lower(const Basis &src, Basis &dst, int i, int j, int a) const {
    int mask = (1 << i) - (2 << j);
    for (auto &[v, c] : src)
      if (c) {
        for (int t = 0; t < count; ++t) {
          if (!(v[t] & (1 << j)) || (v[t] & (1 << i)))
            continue;
          Row w = v;
          int s = edit(w, t, v[t] ^ (1 << j) ^ (1 << i));
          if (!s)
            continue;
          if (std::popcount(unsigned(mask & v[t])) & 1)
            s = -s;
          auto &z = dst[w];
          z = (z + a * s * c) % P;
        }
      }
  }
  void merge(const Basis &src, int j, i64 *out) const {
    for (auto &[v, c] : src)
      if (c) {
        for (int t = 0; t < count; ++t) {
          if (v[t] & (1 << j))
            continue;
          int mask = (v[t] & 31) | (1 << j);
          int a = (std::popcount(unsigned(v[t] & ((1 << j) - 1))) & 1) ? -c : c;
          const int *op = conv + 32 * (v[t] >> 5);
          for (; op[0] >= 0; op += 3) {
            Row w = v;
            int s = edit(w, t, 32 * op[1] + mask);
            if (!s)
              continue;
            int h = 0;
            for (int r = 0; r < count; ++r)
              h = (h * 4099 + w[r] + 1) % dim;
            for (int k = 0; k < 6; ++k)
              h = (h * 23) % dim;
            out[op[0] * dim + h] += s * a * op[2];
          }
        }
      }
  }
};
extern "C" void act(int n, int k, int p, int dim, int nb, const int *odd,
                    const int *conv, const int *coeff, const int *sizes,
                    const uint16_t *src, int *out) {
  assert(n <= 20 && p < 2000 && dim < 10000);
  Action a{n, p, dim, odd, conv};
  std::vector<i64> buf(3 * dim);
  for (int i = 0; i < nb; ++i) {
    std::array<Basis, 5> B;
    for (int t = 0; t < sizes[i]; ++t) {
      Row w{};
      for (int j = 0; j < n; ++j)
        w[j] = *src++;
      B[k][w] = *src++;
    }
    std::fill(buf.begin(), buf.end(), 0);
    for (int j = k; j >= 0; --j) {
      for (int d = j + 1; d <= k; ++d)
        a.lower(B[d], B[j], d, j, coeff[j]);
      a.merge(B[j], j, buf.data());
    }
    for (int j = 0; j < 3 * dim; ++j)
      *out++ = int((buf[j] % p + p) % p);
  }
}
extern "C" void flat(int p, int dim, int nr, int const *slices,
                     int const *actions, int const *block, int *out) {
  std::vector<i64> tot(dim);
  int i = 0;
  for (int j = 0; j < nr; ++j) {
    std::fill(tot.begin(), tot.end(), 0);
    while (i < slices[j]) {
      const int *q = actions + 3 * i++;
      const int *b = block + q[0] * dim;
      int d = q[1], a = q[2];
      for (int u = 0; u < dim - d; ++u)
        tot[u + d] += a * b[u];
      for (int u = dim - d; u < dim; ++u)
        tot[u + d - dim] += a * b[u];
    }
    for (auto z : tot)
      *out++ = int((z % p + p) % p);
  }
}
