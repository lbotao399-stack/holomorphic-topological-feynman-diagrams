// Independent check of all closed-slot insertions and open pairings.
// Use three orthogonal current colours, each carried by two odd waves.
#include "operators.hpp"
#include <algorithm>

int inverse(int a) {
  int result = 1;
  for (int n = modulus - 2; n; n /= 2) {
    if (n & 1)
      result = reduce(Wide(result) * a);
    a = reduce(Wide(a) * a);
  }
  return result;
}

int det(std::array<Row, 5> rows) {
  int result = 1;
  for (int k = 0; k < 5; ++k) {
    int i = k;
    while (i < 5 && !rows[i][k])
      ++i;
    if (i == 5)
      return 0;
    if (i != k) {
      std::swap(rows[i], rows[k]);
      result = -result;
    }
    result = reduce(Wide(result) * rows[k][k]);
    int inv = inverse(rows[k][k]);
    for (int j = k + 1; j < 5; ++j) {
      int x = reduce(Wide(rows[j][k]) * inv);
      for (int l = k; l < 5; ++l)
        rows[j][l] = reduce(rows[j][l] - Wide(x) * rows[k][l]);
    }
  }
  return result;
}

using Coeffs = std::array<int, modes + 2>;

// Coefficients of z/(exp(z)-1) by formal division.
Coeffs bernoulli() {
  Coeffs e{}, out{};
  e[0] = out[0] = 1;
  for (int k = 1; k <= modes + 1; ++k) {
    e[k] = reduce(Wide(e[k - 1]) * inverse(k + 1));
    for (int l = 1; l <= k; ++l)
      out[k] = reduce(out[k] - Wide(e[l]) * out[k - l]);
  }
  return out;
}

// Unknown quarter coefficients of the two series. Solve in increasing degree.
Coeffs plus{}, minus_side{};
int factor(int degree, bool same) {
  return reduce(plus[degree] + (same ? 1 : -1) * minus_side[degree]);
}

int unshuffle(unsigned mask, unsigned rest) {
  int s = 1;
  for (unsigned m = mask; m; m &= m - 1) {
    if (__builtin_parity(rest & ((m & -m) - 1)))
      s = -s;
  }
  return s;
}

void check(int n) {
  std::mt19937 gen(340 + n);
  auto draw = [&]() {
    Row r;
    for (auto &x : r)
      x = int(gen() % 17) - 8;
    return r;
  };
  std::vector<Wave> waves;
  for (int i = 0; i < n; ++i)
    waves.push_back({draw(), draw()});
  std::array<Wave, 3> j;
  for (auto &x : j)
    x = {draw(), draw()};
  const unsigned all = (1 << n) - 1;
  Row total = momentum({}, waves, all);
  for (int k = 0; k < 5; ++k)
    j[2].q[k] = -total[k] - j[0].q[k] - j[1].q[k];
  int expected = det({j[0].v, j[1].q, j[1].v, j[2].q, j[2].v});
  std::array<std::vector<Row>, 3> direct;
  for (int k = 0; k < 3; ++k)
    direct[k] = chain(j[k], waves);
  std::array<int, 2> col_P{}, col_R{}, bracket{};
  for (int k = 0; k < 3; ++k) {
    // Replace b by the curvature of j[k] at every position.
    int i = (k + 1) % 3, l = (k + 2) % 3;
    auto with_source = waves;
    with_source.insert(with_source.begin(), j[k]);
    int paired = dot(j[i].v, chain(j[l], with_source).back());
    for (int split = 0; split <= 1; ++split) {
      auto same = [&](int a, int b) {
        return !split || ((a == 2) == (b == 2));
      };
      col_P[split] = reduce(col_P[split] + paired);
      col_R[split] = reduce(col_R[split] + (same(i, l) ? paired : -paired));
      for (unsigned mask = 1; mask < all; ++mask) {
        if (!__builtin_parity(mask))
          continue;
        unsigned rest = all ^ mask;
        auto &x = direct[i][mask];
        auto &y = direct[l][rest];
        Wide tensor = Wide(dot(j[k].q, x)) * dot(j[k].v, y) -
                      Wide(dot(j[k].v, x)) * dot(j[k].q, y);
        Wide c = Wide(factor(__builtin_popcount(mask), same(i, k))) *
                 factor(__builtin_popcount(rest), same(l, k));
        bracket[split] =
            reduce(bracket[split] -
                   Wide(unshuffle(mask, rest)) * reduce(c) * reduce(tensor));
      }
    }
  }
  const Wide d = reduce(Wide(col_P[0]) * col_R[1] - Wide(col_P[1]) * col_R[0]);
  if (n < 18) {
    assert(d);
    Wide r0 = reduce((n == 0 ? expected : 0) - bracket[0]),
         r1 = reduce(-bracket[1]);
    plus[n + 1] = reduce((r0 * col_R[1] - r1 * col_R[0]) * inverse(d));
    minus_side[n + 1] = reduce((col_P[0] * r1 - col_P[1] * r0) * inverse(d));
    const auto c = bernoulli();
    assert(plus[n + 1] == c[n + 2]);
    assert(minus_side[n + 1] == reduce(Wide(c[n + 2]) * ((1 << (n + 2)) - 1)));
  } else {
    assert(!d);
    for (int i = 0; i < 2; ++i)
      assert(!col_P[i] && !col_R[i]);
  }
  std::cout << n << " b, det " << d;
  std::array<int, 2> variation{};
  for (int i = 0; i < 2; ++i)
    variation[i] = reduce(Wide(col_P[i]) * plus[n + 1] +
                          Wide(col_R[i]) * minus_side[n + 1]);
  for (int split = 0; split <= 1; ++split) {
    int source = (!n && !split) ? expected : 0;
    assert(reduce(variation[split] + bracket[split]) == source);
    if (n < 18 && (n || !split))
      assert(variation[split] != 0);
    std::cout << "  " << variation[split] << " " << bracket[split] << " -> "
              << source;
  }
  std::cout << '\n';
}

int main() {
  for (int n = 0; n <= 18; n += 2)
    check(n);
}
