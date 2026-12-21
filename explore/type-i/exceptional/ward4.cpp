// Four integrated Lie derivatives and a boundary in the exceptional equation.
// The first six rows of a sample are u_i, the last six w_i.
// A pairing gives R_i = u_i wedge w_j and p_i = u_i + w_j.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <utility>

#ifdef NDEBUG
#error Enable assertions for the determinant checks
#endif

namespace {
constexpr int prime = 1009;
using Row = std::array<int, 5>;
using Sample = std::array<Row, 12>;
using Minor = std::array<Row, 5>;

int mod(long long value) {
  int r = static_cast<int>(value % prime);
  return r < 0 ? r + prime : r;
}

// Expand the first remaining row. Reduction is inside the recurrence.
int determinant(const Minor &m) {
  int minors[32] = {1};
  for (int mask = 1; mask < 32; ++mask) {
    int count = 0;
    for (int j = mask; j; j &= j - 1)
      ++count;
    int sign = 1;
    long long sum = 0;
    for (int j = 0; j < 5; ++j)
      if (mask & (1 << j)) {
        sum += sign * 1LL * minors[mask ^ (1 << j)] * m[5 - count][j];
        sign *= -1;
      }
    minors[mask] = mod(sum);
  }
  return minors[31];
}

int volume[12][12][12][12][12]; // repeated rows stay zero

void fill_volumes(const Sample &u) {
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j)
      if (i != j)
        for (int k = 0; k < 12; ++k)
          if (k != j && k != i)
            for (int a = 0; a < 12; ++a)
              if (a != k && a != j && a != i)
                for (int b = 0; b < 12; ++b)
                  if (b != a && b != k && b != j && b != i)
                    volume[i][j][k][a][b] =
                        determinant({u[i], u[j], u[k], u[a], u[b]});
}

struct Pattern {
  int x, y, j1, j2, j3, k1, k2, k3;
};
constexpr Pattern patterns[] = {{2, 0, 2, 3, 5, 0, 2, 3},
                                {2, 0, 0, 1, 3, 1, 2, 4},
                                {4, 5, 1, 2, 5, 0, 1, 3},
                                {5, 1, 1, 2, 5, 0, 1, 3}};

// Sum the four representatives followed by the image of a four-form.
// For independent closed two-forms permute whole pairs. For df wedge dg
// extract the term with all six f waves and all six g waves independently.
Row evaluate(const Sample &u, bool independent_pairs) {
  fill_volumes(u);
  std::array<long long, 5> totals{};
  std::array<int, 6> a{0, 1, 2, 3, 4, 5}, b{6, 7, 8, 9, 10, 11};
  do {
    if (independent_pairs)
      for (int i = 0; i < 6; ++i)
        b[i] = a[i] + 6;
    do {
      auto pair = [&](int i, int j, int k) {
        const auto &v = volume[a[i]][b[i]][a[j]][b[j]];
        return v[a[k]] + v[b[k]];
      };
      auto single = [&](int i, int j, int k, int l) {
        const auto &v = volume[a[i]][b[i]];
        auto m = [&](int x, int y) { return v[x][y][a[l]] + v[x][y][b[l]]; };
        return m(a[j], a[k]) + m(a[j], b[k]) + m(b[j], a[k]) + m(b[j], b[k]);
      };
      // Each partial product is at most (8*1008)^2. After reduction
      // at most 720^2 terms of size 1008^2 go into a 64-bit sum.
      for (int h = 0; h < 4; ++h) {
        const auto &z = patterns[h];
        int left = pair(0, 1, z.x) * pair(2, 3, z.y) % prime;
        int right =
            single(4, z.j1, z.j2, z.j3) * single(5, z.k1, z.k2, z.k3) % prime;
        totals[h] += left * right;
      }
      int left = pair(0, 1, 2) * pair(4, 5, 1) % prime;
      int right = single(2, 0, 1, 3) * single(3, 0, 1, 2) % prime;
      totals[4] += left * right;
    } while (!independent_pairs && std::next_permutation(b.begin(), b.end()));
  } while (std::next_permutation(a.begin(), a.end()));
  Row out;
  for (int k = 0; k < 5; ++k)
    out[k] = mod(totals[k]);
  return out;
}

std::pair<Sample, Row> waves(std::mt19937 &rng) {
  Sample u;
  Row q{};
  for (auto &r : u)
    for (int k = 0; k < 5; ++k) {
      r[k] = int(rng() % 7) - 3;
      q[k] -= r[k];
    }
  return {u, q};
}

Row variation(std::mt19937 &rng) {
  auto [u, q] = waves(rng);
  // X = (q_2, -q_1, 0, 0, 0), so the vector wave has zero divergence.
  Row out{};
  for (auto &r : u) {
    int s = r[0] * q[1] - r[1] * q[0];
    if (!s)
      continue;
    for (int k = 0; k < 5; ++k)
      r[k] += q[k];
    auto value = evaluate(u, false);
    for (int k = 0; k < 5; ++k)
      out[k] = mod(out[k] + value[k] * s);
    for (int k = 0; k < 5; ++k)
      r[k] -= q[k];
  }
  assert(out[4] == 0);
  return out;
}
void print(const Row &r) {
  for (int i = 0; i < 5; ++i)
    std::cout << (i ? " " : "") << r[i];
  std::cout << '\n';
}
} // namespace

int main() {
  std::mt19937 rng(671);
  Minor minor{};
  std::cout << "Lie variation of four columns and the boundary modulo " << prime
            << '\n';
  for (int i = 0; i < 4; ++i) {
    minor[i] = variation(rng);
    print(minor[i]);
  }
  minor[4][4] = 1;
  int d = determinant(minor);
  std::cout << "Ward determinant " << d << '\n';
  assert(d == 58);
  auto [u, q] = waves(rng);
  for (int k = 0; k < 5; ++k)
    u[5][k] += q[k];
  minor[4] = evaluate(u, true);
  std::cout << "six independent conserved two-forms\n";
  print(minor[4]);
  int full = determinant(minor);
  std::cout << "combined determinant " << full << '\n';
  assert(full != 0 && full == mod(d * minor[4][4]));
}
