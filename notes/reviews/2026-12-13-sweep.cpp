// Reconstruct every simplex from its sink. Use ordinary signed coefficients
// for the 49 path pairs, with no packed matrix arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct Cell {
  int sign, orientation;
  int through[19];
};
int U[19], V[19], incidence[14][3], degree[14];
int reverse_order[14], out[14][2], in[14][2], nout[14], nin[14];
int chains[19][7], lengths[19];

void trace(int j, int code, int sign, vector<Cell> &cells) {
  int v = reverse_order[j];
  int current[7] = {}, n = 0;
  if (j == 0)
    n = 1;
  for (int k = 0; k < nout[v]; k++) {
    int e = out[v][k];
    for (int l = 0; l < lengths[e]; l++)
      current[n++] = chains[e][l];
  }
  if (j == 13) {
    assert(n == 7);
    Cell c{sign, code, {}};
    for (int l = 0; l < 7; l++)
      for (int e = 0; e < 19; e++)
        if (current[l] >> e & 1)
          c.through[e] |= 1 << l;
    cells.push_back(c);
    return;
  }
  auto set = [&](int e, int first, int last) {
    lengths[e] = last - first;
    for (int i = first; i < last; i++)
      chains[e][i - first] = current[i] | 1 << e;
  };
  if (nin[v] == 1) {
    set(in[v][0], 0, n);
    trace(j + 1, code, sign, cells);
  } else
    for (int i = 0; i < n; i++) {
      set(in[v][0], 0, i + 1);
      set(in[v][1], i, n);
      trace(j + 1, code, sign, cells);
    }
}

vector<Cell> enumerate(int a, int b, int c, int d) {
  vector<Cell> answer;
  // A bit is one for U -> V and zero for V -> U. For each vertex
  // the all-in and all-out masks characterize disallowed orientations.
  int touch[14] = {}, positive[14] = {};
  for (int e = 0; e < 19; e++) {
    touch[U[e]] |= 1 << e;
    touch[V[e]] |= 1 << e;
    positive[U[e]] |= 1 << e;
  }
  int fixed = positive[a] | (touch[b] ^ positive[b]);
  int unused = ((1 << 19) - 1) & ~(touch[a] | touch[b]);
  for (int z = unused;; z = (z - 1) & unused) {
    int code = z | fixed;
    bool ok = true;
    for (int i = 0; i < 14; i++)
      if (i != a && i != b) {
        int u = (code ^ positive[i]) & touch[i];
        if (u == 0 || u == touch[i]) {
          ok = false;
          break;
        }
      }
    if (ok) {
      fill(nout, nout + 14, 0);
      fill(nin, nin + 14, 0);
      int nbr[14] = {}, reach[14] = {};
      for (int e = 0; e < 19; e++) {
        int x = U[e], y = V[e];
        if (!(code >> e & 1))
          swap(x, y);
        out[x][nout[x]++] = e;
        in[y][nin[y]++] = e;
        nbr[x] |= 1 << y;
      }
      int visited = 0;
      while (visited != 16383) {
        int i = 0;
        while (i < 14 && ((visited >> i & 1) || (nbr[i] & ~visited)))
          i++;
        if (i == 14)
          break;
        reverse_order[__builtin_popcount(visited)] = i;
        visited |= 1 << i;
        reach[i] = nbr[i];
        for (int s = nbr[i]; s; s &= s - 1)
          reach[i] |= reach[__builtin_ctz(s)];
      }
      if (visited == 16383) {
        assert(reverse_order[0] == b && reverse_order[13] == a);
        int sign = ((reach[c] >> d) & 1) - ((reach[d] >> c) & 1);
        trace(0, code, sign, answer);
      }
    }
    if (!z)
      break;
  }
  return answer;
}

// Indicator outer products. Pad to eight places per path for contiguous rows.
alignas(64) int8_t table[128][128][64];
int card[128];
void accumulate_pair(const Cell &A, const Cell &B,
                     array<long long, 5> &result) {
  if (A.sign * B.sign < 0) {
    result[4]++;
    return;
  }
  alignas(64) int8_t T[64] = {};
  int flip = A.orientation ^ B.orientation;
  for (int i = 0; i < 14; i++) {
    int e = incidence[i][0], f = incidence[i][1];
    int h = A.through[e], j = B.through[f], k = A.through[f], l = B.through[e];
    auto p = table[h][j], q = table[k][l];
    if (((flip >> e) ^ (flip >> f)) & 1) {
      for (int v = 0; v < 64; v++)
        T[v] += p[v] + q[v];
    } else {
      if (card[h] * card[j] < card[k] * card[l])
        swap(p, q);
      for (int v = 0; v < 64; v++)
        T[v] += p[v] - q[v];
    }
  }
  int z = 0, ss = 0, minv = 100;
  int cols[7] = {};
  for (int i = 0; i < 7; i++) {
    int r = 0;
    for (int j = 0; j < 7; j++) {
      int v = T[8 * i + j] - 2;
      minv = min(minv, v);
      r += v;
      cols[j] += v;
      ss += v * v;
    }
    z += r;
    ss += r * r;
  }
  if (z <= 0) {
    result[0]++;
    return;
  }
  if (minv >= 0) {
    result[1]++;
    return;
  }
  for (int c : cols)
    ss += c * c;
  result[2]++;
  result[3] += 64000000LL * z * z / (49 * (ss + z * z));
}
int main() {
  for (int h = 0; h < 128; h++) {
    card[h] = __builtin_popcount(h);
    for (int k = 0; k < 128; k++)
      for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++)
          table[h][k][8 * i + j] = ((h >> i) & 1) * ((k >> j) & 1);
  }
  int a, b, c, d;
  while (cin >> a >> b >> c >> d) {
    fill(degree, degree + 14, 0);
    for (int i = 0; i < 19; i++) {
      cin >> U[i] >> V[i];
      for (int v : {U[i], V[i]})
        incidence[v][degree[v]++] = i;
    }
    auto first = enumerate(a, b, c, d);
    auto second = enumerate(c, d, a, b);
    array<long long, 5> result{};
    for (auto &p : first)
      for (auto &q : second)
        accumulate_pair(p, q, result);
    for (auto x : result)
      cout << x << " ";
    cout << "\n";
  }
}
