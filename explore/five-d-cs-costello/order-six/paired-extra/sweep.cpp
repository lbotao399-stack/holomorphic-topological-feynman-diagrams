// Sweep bound. Process one assignment at a time, no floating point.
#ifdef NDEBUG
#error "Assertions are required for the replay"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef STRAND_FOUR
#include "strand_moment.hpp"
#endif
using namespace std;
using mask = uint64_t;
struct Simplex {
  int leg[19];
};
struct Chamber {
  int code, count, sign;
  vector<Simplex> pieces;
};
int src[19], dst[19], flags[14][3], degree[14];
int order[14], x[19], y[19];
vector<int> incoming[14], outgoing[14];
vector<int> paths[19];
#ifdef STRAND_PATHS
#include "strand_paths.hpp"
#endif
// Each strand is its directed path so far, encoded by the set of edges.
// At a merge concatenate strands. A split cuts exactly one strand.
void step(int i, vector<Simplex> &res) {
  int v = order[i];
  auto &in = incoming[v];
  auto &out = outgoing[v];
  vector<int> a;
  if (in.empty())
    a = {0};
  for (auto e : in)
    a.insert(a.end(), paths[e].begin(), paths[e].end());
  if (out.empty()) {
    assert(i == 13 && a.size() == 7);
    Simplex s{};
    for (int j = 0; j < 7; j++)
      for (int k = 0; k < 19; k++)
        s.leg[k] |= ((a[j] >> k) & 1) << j;
    res.push_back(s);
    return;
  }
  int p = out[0];
  if (out.size() == 1) {
    paths[p] = a;
    for (int &h : paths[p])
      h |= 1 << p;
    step(i + 1, res);
  } else {
    int q = out[1];
    for (int j = 0; j < int(a.size()); j++) {
      paths[p].assign(a.begin(), a.begin() + j + 1);
      paths[q].assign(a.begin() + j, a.end());
      for (int &h : paths[p])
        h |= 1 << p;
      for (int &h : paths[q])
        h |= 1 << q;
      step(i + 1, res);
    }
  }
}
void read(vector<Chamber> &rows) {
  int n;
  assert(scanf("%d", &n) == 1);
  rows.resize(n);
  for (auto &a : rows) {
    assert(scanf("%d%d%d", &a.code, &a.count, &a.sign) == 3);
    for (int i = 0; i < 14; i++) {
      incoming[i].clear();
      outgoing[i].clear();
    }
    int deg[14] = {};
    for (int k = 0; k < 19; k++) {
      x[k] = src[k];
      y[k] = dst[k];
      if (!(a.code >> k & 1))
        swap(x[k], y[k]);
      incoming[y[k]].push_back(k);
      outgoing[x[k]].push_back(k);
      deg[y[k]]++;
    }
    int size = 0;
    for (int v = 0; v < 14; v++)
      if (!deg[v])
        order[size++] = v;
    assert(size == 1);
    for (int j = 0; j < size; j++)
      for (int k : outgoing[order[j]])
        if (--deg[y[k]] == 0)
          order[size++] = y[k];
    assert(size == 14);
    step(0, a.pieces);
    assert(a.count == int(a.pieces.size()));
  }
}
// Entries (i,j) of a 7 by 7 matrix use bit 8*i+j.
// Lookup products of the two sets of paths through prescribed flags.
mask table[128][128];
void init() {
  for (int i = 0; i < 128; i++)
    for (int j = 0; j < 128; j++)
      for (int k = 0; k < 7; k++)
        if (i >> k & 1)
          table[i][j] |= mask(j) << (8 * k);
}
const mask full = 0x7f7f7f7f7f7f7fULL;
int bits(mask m) { return __builtin_popcountll(m); }
long long measure[5];
// Build the coefficient matrix of the signed determinant lower bound.
// The first coordinate flow and the second have relative sign 'diff'.
// Incidence signs at the current vertex only change a common factor.
void test(const Simplex &a, const Simplex &b, int diff) {
  mask p[14], n[14];
  int mu = -98;
  for (int k = 0; k < 14; k++) {
    int e = flags[k][0], f = flags[k][1];
    mask u = table[a.leg[e]][b.leg[f]], v = table[a.leg[f]][b.leg[e]];
    // At opposite relative signs the two products add. Otherwise
    // they subtract. Flip each difference to have nonnegative sum.
    if (!((diff >> e ^ diff >> f) & 1)) {
      mask t = u & v;
      u ^= t;
      v ^= t;
    } else {
      assert(!(u & v));
      u |= v;
      v = 0;
    }
    int s = bits(u) - bits(v);
    if (s < 0) {
      swap(u, v);
      s = -s;
    }
    mu += s;
    p[k] = u;
    n[k] = v;
  }
  if (mu <= 0) {
    measure[0]++;
#ifdef STRAND_PATHS
#ifdef STRAND_CONDITION
    bypass::condition::matrix = nullptr;
#endif
    pencil::price(a, b, 0);
#endif
    return;
  }
  // Compute 49 integer sums in parallel with five binary digit planes.
  // Every shifted entry is between 0 and 28, inclusive.
  mask c[5] = {0, full, full, full, 0}; // start with 14 = (16 - 2)
  for (int k = 0; k < 14; k++) {
    mask u = p[k], v = n[k];
    for (int j = 0; j < 5 && (u | v); j++) {
      mask t = u | v;
      u &= c[j];
      v &= ~c[j];
      c[j] ^= t;
    }
  }
  if (c[4] == full) {
    measure[1]++;
    return;
  }
  measure[2]++;
#ifdef STRAND_FOUR
  int C[7][7];
#endif
  int sum = 0, r = 0, cols[7] = {};
  for (int i = 0; i < 7; i++) {
    int row = 0;
    for (int j = 0; j < 7; j++) {
      int z = -16;
      for (int k = 0; k < 5; k++)
        z += int(c[k] >> (i * 8 + j) & 1) << k;
#ifdef STRAND_FOUR
      C[i][j] = z;
#endif
      sum += z * z;
      row += z;
      cols[j] += z;
    }
    r += row * row;
  }
  for (int j = 0; j < 7; j++)
    r += cols[j] * cols[j];
  // Round down the fraction excluded by the moment inequality.
  long long ratio = 1000000LL * 64 * mu * mu / (49 * (mu * mu + r + sum));
  assert(ratio > 0 && ratio < 1000000);
#ifdef STRAND_FOUR
  strand::Moments m;
  m.get(C);
  assert(m.m1 == mu * (strand::D / 49));
  assert(m.m2 == (mu * mu + r + sum) * (strand::D / 3136));
  ratio = max<long long>(ratio, m.excluded());
#endif
  measure[3] += ratio;
#ifdef STRAND_PATHS
#ifdef STRAND_CONDITION
  bypass::condition::matrix = C;
#endif
  pencil::price(a, b, ratio);
#endif
}
int main() {
  init();
#ifdef STRAND_PATHS
  pencil::init();
#endif
  int i;
  while (scanf("%d", &i) == 1) {
    fill(degree, degree + 14, 0);
    fill(measure, measure + 5, 0);
#ifdef STRAND_PATHS
#ifdef STRAND_BYPASS
#ifdef STRAND_CONDITION
    bypass::condition::gain = bypass::condition::active = 0;
#endif
    bypass::gain = bypass::packed = bypass::active = 0;
#endif
    pencil::gain = pencil::saturated = pencil::active = 0;
#endif
    for (int e = 0; e < 19; e++) {
      assert(scanf("%d%d", &src[e], &dst[e]) == 2);
      for (int v : {src[e], dst[e]})
        flags[v][degree[v]++] = e;
    }
    for (int v = 0; v < 14; v++)
      assert(degree[v] == (v < 10 ? 3 : 2));
    vector<Chamber> a, b;
    read(a);
    read(b);
    for (auto &x : a)
      for (auto &y : b) {
        if (x.sign * y.sign < 0) {
          measure[4] += x.count * y.count;
          continue;
        }
#ifdef STRAND_PATHS
        pencil::prepare(x.code, y.code);
#endif
        for (auto &p : x.pieces)
          for (auto &q : y.pieces)
            test(p, q, x.code ^ y.code);
      }
#ifdef STRAND_PATHS
#ifdef STRAND_BYPASS
#ifdef STRAND_CONDITION
    printf("%lld %lld ", bypass::condition::gain, bypass::condition::active);
#endif
    printf("%lld %lld %lld ", bypass::gain, bypass::packed, bypass::active);
#endif
    printf("%lld %lld %lld ", pencil::gain, pencil::active, pencil::saturated);
#endif
    printf("%d %lld %lld %lld %lld %lld\n", i, measure[0], measure[1],
           measure[2], measure[3], measure[4]);
  }
}
