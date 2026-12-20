// A matrix of evaluations of independently polarized invariant contractions.
// We need only attain the ambient dimensions. No spanning hypothesis is used.
#include <random>

namespace witness {
using Labels = std::array<int, 7>;
struct Test {
  Int scalar[128]{};
  Vec out[128]{};
  Int pairs[7][7]{};
  explicit Test(const Input &row) {
    const int n = row.size();
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        pairs[i][j] = dot(row[i].u, row[j].p);
    for (int mask = 0; mask < (1 << n); mask++) {
      const int size = __builtin_popcount(mask);
      if (size != 5 && size != 4)
        continue;
      std::array<Vec, 5> rows{};
      int j = 0;
      for (int i = 0; i < n; i++)
        if (mask >> i & 1)
          rows[j++] = row[i].p;
      if (size == 5)
        scalar[mask] = det(rows, 5);
      else if (n == 7)
        out[mask] = dual(rows);
    }
  }
};
int permute(int mask, const Labels &perm, int &sign) {
  int out = 0;
  for (int i = 0; i < 7; i++)
    if (mask >> i & 1) {
      const int bit = 1 << perm[i];
      if (__builtin_parity(out & -bit))
        sign = -sign;
      out |= bit;
    }
  return out;
}
struct Term {
  Labels image;
  int first, second, sign;
  Int value(const Test &z, int n) const {
    Int v = sign * z.scalar[first];
    for (int i = 0; i < n && v; i++)
      v *= z.pairs[i][image[i]];
    return v;
  }
};
std::vector<Term> alternate(std::mt19937 &rng, int n) {
  int a, b;
  Labels f{};
  while (true) {
    Labels count{};
    auto select = [&](int size) {
      int mask = 0;
      while (size) {
        int i = rng() % n;
        if ((mask >> i) & 1)
          continue;
        count[i]++;
        mask |= 1 << i;
        size--;
      }
      return mask;
    };
    a = select(5);
    b = select(11 - n);
    for (int i = 0; i < n; i++) {
      f[i] = (i + 1 + rng() % (n - 1)) % n;
      count[f[i]]++;
    }
    if (*std::min_element(count.begin(), count.begin() + n) >= 2)
      break;
  }
  Labels perm = {0, 1, 2, 3, 4, 5, 6};
  std::vector<Term> result;
  result.reserve(n == 7 ? 5040 : 720);
  do {
    Term t{};
    t.sign = 1;
    permute((1 << n) - 1, perm, t.sign);
    t.first = permute(a, perm, t.sign);
    t.second = permute(b, perm, t.sign);
    for (int i = 0; i < n; i++)
      t.image[perm[i]] = perm[f[i]];
    result.push_back(t);
  } while (std::next_permutation(perm.begin(), perm.begin() + n));
  return result;
}

constexpr int prime = 1009;
std::vector<int> column(const std::vector<Term> &items,
                        const std::vector<Test> &tests, int n) {
  std::vector<int> result;
  for (auto &z : tests) {
    Vec v{};
    for (auto &t : items) {
      Int k = t.value(z, n);
      if (!k)
        continue;
      if (n == 7)
        v = add(v, z.out[t.second], k);
      else
        v[0] += k * z.scalar[t.second];
    }
    for (int i = 0; i < (n == 7 ? 5 : 1); i++)
      result.push_back((v[i] % prime + prime) % prime);
  }
  return result;
}
void independent(int n, int target, const std::vector<Test> &tests) {
  std::mt19937 rng(937831);
  std::vector<std::vector<int>> pivots(tests.size() * (n == 7 ? 5 : 1));
  int rank = 0, trials = 0;
  for (; trials < 1100 && rank < target; trials++) {
    auto c = column(alternate(rng, n), tests, n);
    for (size_t i = 0; i < c.size(); i++) {
      if (!c[i])
        continue;
      auto &row = pivots[i];
      if (row.empty()) {
        int inv = 1;
        while (c[i] * inv % prime != 1)
          inv++;
        for (auto &x : c)
          x = x * inv % prime;
        row = std::move(c);
        rank++;
        break;
      }
      int y = prime - c[i];
      for (size_t j = i; j < c.size(); j++)
        c[j] = (c[j] + y * row[j]) % prime;
    }
  }
  std::cout << n << ' ' << tests.size() << ' ' << rank << ' ' << trials
            << std::endl;
  assert(rank == target);
}
} // namespace witness
