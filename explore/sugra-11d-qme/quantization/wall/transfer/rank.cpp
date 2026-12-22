// Column rank over the prime field.  Input is a sparse matrix, one column per
// line.
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

int main() {
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);
  int rows, cols, p;
  if (!(std::cin >> rows >> cols >> p))
    return 1;
  assert(p == 1009 && rows >= 0 && cols > 0);
  std::vector<int> inverse(p, 1);
  for (int j = 2; j < p; ++j)
    inverse[j] = p - (p / j) * inverse[p % j] % p;
  std::vector<std::vector<std::pair<int, int>>> pivots(rows);
  std::vector<int> column(rows);
  int rank = 0;
  for (int j = 0; j < cols; ++j) {
    int count;
    if (!(std::cin >> count))
      return 2;
    int top = -1;
    while (count-- > 0) {
      int r, x;
      if (!(std::cin >> r >> x))
        return 3;
      assert(r >= 0 && r < rows && x > 0 && x < p && !column[r]);
      column[r] = x;
      if (r > top)
        top = r;
    }
    for (int r = top; r >= 0; --r) {
      if (!column[r])
        continue;
      auto &pivot = pivots[r];
      if (pivot.empty()) {
        int d = inverse[column[r]];
        for (int i = r; i >= 0; --i)
          if (column[i]) {
            pivot.emplace_back(i, column[i] * d % p);
            column[i] = 0;
          }
        assert(pivot.front().second == 1);
        ++rank;
        break;
      }
      int scale = p - column[r];
      for (auto [i, x] : pivot)
        column[i] = (column[i] + scale * x) % p;
      assert(column[r] == 0);
    }
  }
  std::cout << rank << '\n';
}
