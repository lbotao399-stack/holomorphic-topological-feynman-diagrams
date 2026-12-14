// Alternating trace word sums for all odd decoration sets at seventh order.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using Tensor = array<array<int, 4>, 6>;
int main() {
  int h;
  while (cin >> h) {
    assert(h == 2 || h == 4 || h == 6);
    int n = 2 * h + 2, m = 3 * h + 1, p = 2 * m + 4;
    int ends[19], pairing[42], deg[14]{}, port[14][3];
    for (int i = 0; i < 4; i++) {
      port[n - 4 + i][deg[n - 4 + i]++] = i;
      pairing[i] = i;
    }
    for (int i = 0; i < m; i++) {
      int x, y;
      cin >> x >> y;
      assert(cin && 0 <= x && x < n && 0 <= y && y < n && x != y &&
             deg[x] < 3 && deg[y] < 3);
      ends[i] = (1 << x) | (1 << y);
      port[x][deg[x]++] = 2 * i + 4;
      port[y][deg[y]++] = 2 * i + 5;
      pairing[2 * i + 4] = 2 * i + 5;
      pairing[2 * i + 5] = 2 * i + 4;
    }
    for (int i = 0; i < n; i++)
      assert(deg[i] == 3);
    int order[64];
    fill(begin(order), end(order), -1);
    array<int, 3> w = {1, 2, 3};
    int count = 0;
    do {
      order[w[0] * 16 + w[1] * 4 + w[2]] = count++;
    } while (next_permutation(w.begin(), w.end()));
    vector<int> odd;
    for (int i = 1; i < (1 << n); i++) {
      int k = __builtin_popcount(i);
      if ((k & 1) && k <= 7 - h)
        odd.push_back(i);
    }
    vector<Tensor> sums(odd.size());
    for (int bits = 0; bits < (1 << n); bits++) {
      int perm[42];
      for (int i = 0; i < n; i++) {
        int a = port[i][0], b = port[i][1 + ((bits >> i) & 1)],
            c = port[i][2 - ((bits >> i) & 1)];
        perm[a] = b;
        perm[b] = c;
        perm[c] = a;
      }
      auto boundary = [&](int mask) {
        uint64_t rest = (uint64_t(1) << p) - 1;
        int face = -1, idx = 0;
        while (rest) {
          int f = __builtin_ctzll(rest), a = f;
          do {
            rest ^= uint64_t(1) << a;
            if (a < 4)
              idx = 4 * idx + a;
            int b = a >= 4 && (mask >> ((a - 4) / 2) & 1) ? a : pairing[a];
            a = perm[b];
          } while (a != f);
          if (rest & 15)
            return pair<int, int>{-1, 0};
          ++face;
        }
        assert(0 <= idx && idx < 64 && order[idx] >= 0);
        return pair<int, int>{order[idx], face};
      };
      auto plain = boundary(0);
      if (h == 6 && plain.first < 0)
        continue;
      for (size_t z = 0; z < odd.size(); z++) {
        int S = odd[z], k = __builtin_popcount(S), eligible = 0;
        if (k > 1)
          for (int i = 0; i < m; i++)
            if ((ends[i] & S) == ends[i])
              eligible |= 1 << i;
        int mask = eligible;
        while (true) {
          auto [word, face] = mask ? boundary(mask) : plain;
          if (word >= 0) {
            int cuts = __builtin_popcount(mask);
            int r = face - cuts + k - 1;
            assert(0 <= r && r <= 6 && !(r & 1));
            sums[z][word][r / 2] +=
                ((__builtin_parity(bits & ~S) + cuts) & 1) ? -1 : 1;
          }
          if (mask == 0)
            break;
          mask = (mask - 1) & eligible;
        }
      }
    }
    if (h == 6) {
      Tensor high{};
      for (auto &sum : sums)
        for (int i = 0; i < 6; i++)
          for (int j = 0; j < 4; j++)
            high[i][j] = max(high[i][j], abs(sum[i][j]));
      for (auto &a : high)
        for (int x : a)
          cout << x << ' ';
      cout << '\n';
    } else {
      for (size_t z = 0; z < odd.size(); z++) {
        cout << odd[z];
        for (auto &a : sums[z])
          for (int x : a)
            cout << ' ' << x;
        cout << '\n';
      }
    }
  }
}
