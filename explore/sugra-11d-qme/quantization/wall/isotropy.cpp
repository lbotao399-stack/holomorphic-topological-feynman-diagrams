// Sp(4) invariant Hamiltonian cochains with scalar spectators.
// Every edge denotes a pairing of horizontal momenta. Index order is
// Hamiltonians, vertical generators, scalar labels. All labels start at 0.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <functional>
#include <iostream>
#include <unordered_map>
#include <vector>

using namespace std;
constexpr int mod = 1009;
int base_edges = 8;
int comb[16][16], invs[mod];
struct Graph {
  int n;
  int e[6][6] = {};
  int edge(int i, int j) const { return i < j ? e[i][j] : e[j][i]; }
  uint64_t code() const {
    uint64_t u = 0;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++)
        u = (u << 4) + e[i][j];
    return u;
  }
  pair<uint64_t, int> canonical(int h, bool skew) const {
    uint64_t first = code();
    int sign = 1;
    int p[6] = {0, 1, 2, 3, 4, 5};
    while (next_permutation(p, p + h)) {
      uint64_t u = 0;
      int sg = 1;
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
          int v = edge(p[i], p[j]);
          u = (u << 4) + v;
          if (p[i] > p[j] && ((v + skew) % 2))
            sg = -sg;
        }
      if (u < first)
        first = u, sign = sg;
      else if (u == first && sign != sg)
        sign = 0;
    }
    return {first, sign};
  }
};
// With pf=1 enumerate the multiplier of the six-label Pfaffian.
void graphs(int h, int r, int s, int pf,
            const function<void(const Graph &, uint64_t)> &emit) {
  int n = h + r + s;
  Graph g;
  g.n = n;
  int rem[6] = {};
  for (int i = 0; i < n; i++)
    rem[i] = max(0, (i < h ? 3 : i < h + r ? 1 : 0) - pf);
  vector<pair<int, int>> edges;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      edges.emplace_back(i, j);
  auto rec = [&](auto &&step, int pos, int left) -> void {
    if (pos == (int)edges.size()) {
      if (left)
        return;
      for (int i = 0; i < n; i++)
        if (rem[i] > 0)
          return;
      auto [id, sg] = g.canonical(h, !pf);
      if (sg && id == g.code())
        emit(g, id);
      return;
    }
    auto [i, j] = edges[pos];
    int lb = (j == n - 1) ? max(0, rem[i]) : 0;
    if (pos + 1 == (int)edges.size())
      lb = left;
    for (int k = lb; k <= left; k++) {
      rem[i] -= k;
      rem[j] -= k;
      g.e[i][j] = k;
      int needed = 0;
      for (int l = 0; l < n; l++)
        needed += max(rem[l], 0);
      if (needed <= (left - k) * 2)
        step(step, pos + 1, left - k);
      rem[i] += k;
      rem[j] += k;
    }
  };
  rec(rec, 0, base_edges + h - 3 * pf);
}
using Row = vector<pair<int, int>>;
// Sparse row reduction. Two levels of bitsets track pending columns.
struct Matrix {
  vector<Row> piv;
  int rank = 0;
  vector<bool> used;
  vector<int> work;
  vector<uint64_t> flags, regions;
  Matrix(int total)
      : piv(total), used(total), work(total), flags((total + 63) / 64),
        regions((total + 4095) / 4096) {
    assert(total < 500000);
  }
  void put(int i, int val) {
    work[i] += val;
    flags[i >> 6] |= uint64_t(1) << (i & 63);
    regions[i >> 12] |= uint64_t(1) << ((i >> 6) & 63);
  }
  void add(const Row &a) {
    for (auto [i, x] : a)
      put(i, x);
    int pivot = -1;
    int scale = 0;
    for (int j = 0; j < (int)regions.size(); j++) {
      while (regions[j]) {
        int w = j * 64 + __builtin_ctzll(regions[j]);
        while (flags[w]) {
          int k = __builtin_ctzll(flags[w]), i = (w << 6) + k;
          flags[w] &= flags[w] - 1;
          int v = work[i] % mod;
          if (v < 0)
            v += mod;
          work[i] = 0;
          if (!v)
            continue;
          if (pivot >= 0) {
            piv[pivot].emplace_back(i, v * scale % mod);
            continue;
          }
          if (!used[i]) {
            used[i] = true;
            pivot = i;
            scale = invs[v];
            ++rank;
          } else {
            int mult = mod - v;
            for (auto [b, y] : piv[i])
              put(b, mult * y % mod);
          }
        }
        regions[j] &= regions[j] - 1;
      }
    }
  }
};
vector<pair<array<int, 6>, int>> matchings;
void init() {
  for (int i = 0; i < 16; i++) {
    comb[i][0] = comb[i][i] = 1;
    for (int j = 1; j < i; j++)
      comb[i][j] = comb[i - 1][j] + comb[i - 1][j - 1];
  }
  for (int i = 1; i < mod; i++)
    for (int j = 1; j < mod; j++)
      if (i * j % mod == 1)
        invs[i] = j;
  array<int, 6> p = {0, 1, 2, 3, 4, 5};
  do {
    if (p[0] > p[1] || p[2] > p[3] || p[4] > p[5] || p[0] > p[2] || p[2] > p[4])
      continue;
    int sg = 1;
    for (int i = 0; i < 6; i++)
      for (int j = i + 1; j < 6; j++)
        if (p[i] > p[j])
          sg = -sg;
    matchings.emplace_back(p, sg);
  } while (next_permutation(p.begin(), p.end()));
  assert(matchings.size() == 15);
}
template <class Callback> void merges(const Graph &g, int h, Callback cb) {
  for (int i = 0; i <= h; i++)
    for (int j = i + 1; j < g.n; j++) {
      if (g.e[i][j] != 1)
        continue;
      // Return the bracket at position j after removing i.
      int f = i % 2 ? 1 : -1;
      Graph b;
      b.n = g.n - 1;
      for (int k = 0; k < g.n; k++)
        if (k != i)
          for (int l = k + 1; l < g.n; l++)
            if (l != i)
              b.e[k - (k > i)][l - (l > i)] = g.e[k][l];
      int jj = j - 1;
      for (int k = 0; k < g.n; k++)
        if (k != i && k != j) {
          int u = g.edge(i, k), v = g.edge(j, k);
          f = f * comb[u + v][u] % mod;
          // Pairings crossing the returned slot reverse their order.
          if (i < k && k < j && u % 2)
            f = -f;
          int kk = k - (k > i);
          b.e[min(jj, kk)][max(jj, kk)] = u + v;
        }
      auto [id, sg] = b.canonical(h, true);
      if (sg)
        cb(id, f * sg);
    }
}
pair<int, int> calc(int h, int r) {
  int s = 3;
  unordered_map<uint64_t, int> col, pf;
  graphs(h, r, s, 0,
         [&](const auto &, uint64_t id) { col.emplace(id, col.size()); });
  if (h + r + s == 5)
    graphs(h + 1, r, s, 1,
           [&](const auto &, uint64_t id) { pf.emplace(id, pf.size()); });

  Matrix a(col.size() + pf.size());
  int rows = 0;
  vector<vector<Row>> all(32);
  graphs(h + 1, r, s, 0, [&](auto &g, uint64_t) {
    ++rows;
    Row u;
    merges(g, h, [&](uint64_t id, int f) {
      u.emplace_back(pf.size() + col.at(id), f);
    });
    if (!pf.empty())
      for (auto &[p, sign] : matchings) {
        Graph b = g;
        bool ok = true;
        for (int i = 0; i < 6; i += 2)
          if (--b.e[p[i]][p[i + 1]] < 0) {
            ok = false;
            break;
          }
        if (!ok)
          continue;
        auto [key, sg] = b.canonical(h + 1, false);
        if (sg)
          u.emplace_back(pf.at(key), sg * sign);
      }
    sort(u.begin(), u.end());
    Row x;
    for (auto [i, w] : u) {
      if (x.empty() || i != x.back().first)
        x.emplace_back(i, w);
      else
        x.back().second = (x.back().second + w) % mod;
    }
    x.erase(remove_if(x.begin(), x.end(),
                      [](const auto &z) { return z.second == 0; }),
            x.end());
    if (!x.empty())
      all.at(x.size()).push_back(std::move(x));
  });
  for (auto &b : all)
    for (auto &x : b)
      a.add(x);
  cout << h << " " << r << " " << col.size() << " " << rows << " " << pf.size()
       << " " << a.rank << " " << a.rank - (int)pf.size() << endl;
  return {(int)col.size(), a.rank - (int)pf.size()};
}
int main(int argc, char **) {
  if (argc > 1)
    base_edges = 9;
  init();
  cout << "H V columns rows pfaffians augmented_rank differential_rank" << endl;
  for (int r = 0; r <= 2; r++) {
    int previous = 0;
    for (int h = 0; h <= 2 - r; h++) {
      auto [size, out] = calc(h, r);
      assert(size == previous + out);
      previous = out;
    }
  }
}
