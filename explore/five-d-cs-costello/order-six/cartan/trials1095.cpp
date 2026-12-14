// Proposal only. The independent verifier recomputes the beta bound for the
// returned order.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
using namespace std;
struct Event {
  int root, a, b;
};
struct Move {
  int previous, next, edge, first, last;
};
constexpr int power(int j) { return !j ? 1 : 3 * power(j - 1); }
constexpr int N = power(9);
extern "C" void proposals(int n, const int *trees, const double *P,
                          int *orders) {
  array<int, N> t{};
  vector<int> codes;
  for (int j = 0; j < 75; j++) {
    int z = 0;
    for (int i = 0; i < 9; i++)
      z += power(i) * (1 + trees[9 * j + i]);
    codes.push_back(z);
    t[z] = 1;
  }
  vector<Event> sums, pairs;
  // All marginals of the tree law. Ternary digit 0 forgets the bit.
  array<vector<int>, 512> by_mask;
  for (int z = N - 1; z >= 0; z--) {
    int k = 0, mask = 0;
    for (int i = 0; i < 9; i++) {
      if (z / power(i) % 3)
        mask |= 1 << i;
      else
        k = power(i);
    }
    if (k && (t[z + k] || t[z + 2 * k])) {
      sums.push_back({z, z + k, z + 2 * k});
      t[z] = 1;
    }
    if (t[z])
      by_mask[mask].push_back(z);
  }
  vector<Move> moves;
  for (int b = 1; b < 511; b++)
    for (int i = 0; i < 9; i++)
      if (b & (1 << i)) {
        int prev = b ^ (1 << i), k = power(i), start = pairs.size();
        for (int z : by_mask[prev])
          if (t[z + k] && t[z + 2 * k])
            pairs.push_back({z, z + k, z + 2 * k});
        if (int(pairs.size()) > start)
          moves.push_back({prev, b, i, start, int(pairs.size())});
      }
  array<double, N> p{};
  for (int g = 0; g < n; g++) {
    for (int j = 0; j < 75; j++)
      p[codes[j]] = P[g * 75 + j];
    for (auto [z, a, b] : sums)
      p[z] = p[a] + p[b];
    array<double, 512> value;
    value.fill(1e90);
    value[0] = 0;
    array<int, 512> selected{};
    for (auto [prev, b, i, start, last] : moves) {
      double h = 0;
      for (int u = start; u < last; u++) {
        auto [z, a, d] = pairs[u];
        h += p[a] * p[d] / p[z];
      }
      h *= 7.5;
      double cost = value[prev] - .5 * log(h) + 1 / (12 * h);
      if (cost < value[b])
        value[b] = cost, selected[b] = i;
    }
    for (int i = 0; i < 9; i++)
      if (value[511 ^ (1 << i)] < value[511]) {
        value[511] = value[511 ^ (1 << i)];
        selected[511] = i;
      }
    int b = 511;
    for (int l = 8; l >= 0; l--) {
      int i = selected[b];
      orders[g * 9 + l] = i;
      b ^= 1 << i;
    }
  }
}
