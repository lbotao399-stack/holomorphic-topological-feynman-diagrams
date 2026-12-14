// Count volumes of positive flows at two sources and a common sink.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;
struct Graph {
  int h, n, m, src[19], dst[19], u[19], v[19], last[14]{}, done[19]{};
  int64_t count[256][2][7]{};
  int inc[14][2], out[14][2], indeg[14], outdeg[14], reach[14], ord[14],
      powers[19]{};
  int first, other;
  int64_t acc[7];
  void reduce(int l, int r, int s) {
    if (l < 0) {
      assert(r + s == h);
      ++acc[r];
      return;
    }
    int a = ord[l], k = outdeg[a];
    int b = inc[a][0], q = out[a][0];
    if (k == 2) {
      int e = powers[q] + powers[out[a][1]] + 1;
      if (!indeg[a]) {
        assert(a == first || a == other);
        reduce(l - 1, r + e * (a == first), s + e * (a == other));
      } else {
        powers[b] = e;
        reduce(l - 1, r, s);
      }
    } else {
      assert(k == 1);
      int e = powers[q];
      if (indeg[a] == 2) {
        int c = inc[a][1];
        for (int j = 0; j <= e; j++) {
          powers[b] = j;
          powers[c] = e - j;
          reduce(l - 1, r, s);
        }
      } else if (a == first || a == other) {
        for (int j = 0; j <= e; j++) {
          powers[b] = e - j;
          reduce(l - 1, r + j * (a == first), s + j * (a == other));
        }
      } else {
        powers[b] = e;
        reduce(l - 1, r, s);
      }
    }
  }
  int slot(int i) const { return n - 4 + i; }
  void pair_vol(int a, int b, int s) {
    first = a;
    other = b;
    fill_n(acc, 7, 0);
    powers[inc[s][0]] = powers[inc[s][1]] = 0;
    reduce(n - 2, 0, 0);
    int o = 4 * n - 10 - a - b - s;
    for (int pass = 0; pass < 2; pass++) {
      int id =
          64 * (o + 4 - n) + 16 * (a + 4 - n) + 4 * (b + 4 - n) + (s + 4 - n);
      int t = (reach[o] >> a) & 1;
      for (int j = 0; j <= h; j++)
        count[id][t][pass ? h - j : j] += acc[j];
      swap(a, b);
    }
  }
  void visit(int ns, int sink) {
    fill_n(indeg, n, 0);
    fill_n(outdeg, n, 0);
    for (int i = 0; i < m; i++) {
      inc[dst[i]][indeg[dst[i]]++] = i;
      out[src[i]][outdeg[src[i]]++] = i;
    }
    int len = 0, q[14];
    copy_n(indeg, n, q);
    for (int i = 0; i < n; i++)
      if (!q[i])
        ord[len++] = i;
    for (int i = 0; i < len; i++) {
      int b = ord[i];
      for (int j = 0; j < outdeg[b]; j++) {
        int t = dst[out[b][j]];
        if (!--q[t])
          ord[len++] = t;
      }
    }
    if (len < n)
      return;
    assert(ord[n - 1] == sink);
    for (int i = n - 1; i >= 0; i--) {
      int b = ord[i];
      reach[b] = 1 << b;
      for (int j = 0; j < outdeg[b]; j++)
        reach[b] |= reach[dst[out[b][j]]];
    }
    if (ns == 2)
      pair_vol(ord[0], ord[1], sink);
    else
      for (int i = n - 4; i < n; i++)
        if (i != ord[0] && i != sink)
          pair_vol(ord[0], i, sink);
  }
  void orient(int i, int in, int causes) {
    for (int flip = 0; flip < 2; flip++) {
      int x = flip ? u[i] : v[i], y = flip ? v[i] : u[i];
      int a = in | (1 << y), b = causes | (1 << x);
      if ((a & b & done[i]) != done[i])
        continue;
      src[i] = x;
      dst[i] = y;
      if (i + 1 < m) {
        orient(i + 1, a, b);
        continue;
      }
      int mask = (1 << n) - 1;
      int ns = __builtin_popcount(mask ^ a);
      if ((ns == 1 || ns == 2) && __builtin_popcount(mask ^ b) == 1)
        visit(ns, __builtin_ctz(mask ^ b));
    }
  }
  void run() {
    assert(h == 2 || h == 4 || h == 6);
    n = 2 * h + 2;
    m = 3 * h + 1;
    array<pair<int, int>, 19> E;
    for (int i = 0; i < m; i++) {
      int x, y;
      cin >> x >> y;
      assert(x >= 0 && x < n && y >= 0 && y < n && x != y);
      E[i] = minmax(x, y);
    }
    sort(E.begin(), E.begin() + m);
    for (int i = 0; i < m; i++) {
      u[i] = E[i].first;
      v[i] = E[i].second;
      last[u[i]] = last[v[i]] = i;
    }
    for (int i = 0; i < n - 4; i++)
      done[last[i]] |= 1 << i;
    orient(0, 0, 0);
    array<int, 4> p = {0, 1, 2, 3};
    do {
      int id = 64 * p[0] + 16 * p[1] + 4 * p[2] + p[3];
      for (int r = 0; r < 2; r++)
        for (int j = 0; j <= h; j++)
          cout << count[id][r][j] << ' ';
    } while (next_permutation(p.begin(), p.end()));
    cout << '\n';
  }
};
int main() {
  int h;
  while (cin >> h) {
    Graph g{};
    g.h = h;
    g.run();
  }
}
