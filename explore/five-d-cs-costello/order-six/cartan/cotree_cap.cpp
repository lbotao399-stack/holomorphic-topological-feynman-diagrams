// Upper bounds on sums over ordered log sectors.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using W = __uint128_t;
string decimal(W x) {
  string s;
  do {
    s += char('0' + x % 10);
    x /= 10;
  } while (x > 0);
  reverse(s.begin(), s.end());
  return s;
}
int main() {
  int h, terms;
  while (cin >> h >> terms) {
    assert(h == 5 || h == 6);
    int n = 3 * h - 3, v = n + 1 - h, all = (1 << n) - 1;
    array<int, 15> a, b;
    for (int i = 0; i < n; i++) {
      cin >> a[i] >> b[i];
      assert(0 <= a[i] && a[i] < v && 0 <= b[i] && b[i] < v);
    }
    vector<int> rank(all + 1), card(all + 1);
    vector<int> bases;
    for (int S = 0; S <= all; S++) {
      array<int, 10> p;
      for (int i = 0; i < v; i++)
        p[i] = i;
      int c = v;
      for (int i = 0; i < n; i++)
        if (!(S >> i & 1) && p[a[i]] != p[b[i]]) {
          int old = p[a[i]], nw = p[b[i]];
          --c;
          for (int j = 0; j < v; j++)
            if (p[j] == old)
              p[j] = nw;
        }
      card[S] = __builtin_popcount(S);
      rank[S] = card[S] + 1 - c;
      assert(rank[S] >= 0 && rank[S] <= h);
      if (rank[S] == h && card[S] == h)
        bases.push_back(S);
    }
    vector<int> code(all + 1);
    int p3 = 1;
    for (int i = 0; i < n; i++) {
      for (int x = 0; x < (1 << i); x++)
        code[x + (1 << i)] = code[x] + p3;
      p3 *= 3;
    }
    vector<unsigned short> ways(p3);
    for (int I : bases)
      for (int J : bases)
        ++ways[code[I] + code[J]];
    vector<W> price(all + 1);
    price[0] = W(1) << 64;
    for (int t = 0; t < terms; t++) {
      int m, u, d;
      cin >> m >> u >> d;
      assert((m & u) == u && card[m] + card[u] == h - 2 && card[d] == 6 - h);
      int best = 100;
      for (int S = 1; S < all; S++) {
        int b = card[m & S] + card[u & S], l = card[S], r = rank[S],
            delta = card[d & S];
        int k = max({0, h - rank[all ^ S] - delta, l - 1 + b - 2 * r});
        int gap = 5 * r - 2 * l + 2 - 2 * b - delta + 2 * ((k + 1) / 2);
        assert(gap > 0);
        best = min(best, gap);
        W y = 0;
        for (int f = S; f; f &= f - 1)
          y += price[S ^ (f & -f)];
        price[S] = (2 * y + gap - 1) / gap;
      }
      // Number of admissible ordered basis pairs for each omitted edge.
      // After choosing the curvature basis K, labels of multiplicity two
      // belong to both holomorphic bases.
      int mult = code[all] + code[m] + code[u] + code[d];
      W sum = 0;
      int hi = 0, lo = 100000000;
      for (int i = 0; i < n; i++) {
        int cap = 0, z = 1 << i;
        for (int K : bases) {
          if ((K & d) != d)
            continue;
          int R = K ^ d;
          if (R & z)
            continue;
          if (u & ~(R | z))
            continue;
          cap += ways[mult - code[K] - code[z]];
        }
        hi = max(hi, cap);
        lo = min(lo, cap);
        sum += price[all ^ z];
      }
      cout << bases.size() << " " << best << " " << lo << " " << hi << " "
           << decimal(sum) << "\n";
    }
  }
}
