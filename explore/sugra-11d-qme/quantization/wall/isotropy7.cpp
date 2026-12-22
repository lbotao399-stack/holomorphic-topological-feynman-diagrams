// Divergence-free isotropy at order seven: Sp(4) graph coefficients on up to
// seven horizontal momenta. See isotropy7.md for all column and quotient
// counts.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <functional>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using Key = unsigned __int128;
struct Hash {
  size_t operator()(Key k) const {
    uint64_t v = uint64_t(k) * 0x9e3779b97f4a7c15ULL +
                 (uint64_t(k >> 64) * 0xf1357aea2e62a9c5ULL);
    v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL;
    v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL;
    return v ^ (v >> 31);
  }
};
using Map = unordered_map<Key, int, Hash>;
constexpr int mod = 1009;
int base = 8;
int invs[mod], comb[16][16];
struct Graph {
  int n;
  int g[7][7] = {};
  int e(int i, int j) const { return i < j ? g[i][j] : g[j][i]; }
  Key code(int omit) const {
    Key a = omit + 1;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++)
        a = a * 16 + g[i][j];
    return a;
  }
};
using Perm = array<int, 7>;
struct Element {
  Perm p, ip;
  int sign, skew;
};
// Permute Hamiltonian slots with sign. For s=4 or 5, choose one of
// three characters of the indicated two-block scalar subgroup.
struct Group {
  int n, h, s, r;
  vector<Element> el;
  Group(int h_, int r_, int s_, int sym = 0)
      : n(h_ + r_ + s_), h(h_), s(s_), r(r_) {
    assert(n <= 7 && s <= 5);
    Perm p = {0, 1, 2, 3, 4, 5, 6};
    int a = h + r, b = a + (s == 5 ? 3 : s == 4 ? 2 : 0);
    do {
      int sign = 1, skew = 1;
      Perm ip = {};
      for (int i = 0; i < n; i++) {
        ip[p[i]] = i;
        for (int j = i + 1; j < n; j++)
          if (p[i] > p[j]) {
            sign = -sign;
            if (i < h || (i >= a && i < b && (sym & 1)) ||
                (i >= b && (sym & 2)))
              skew = -skew;
          }
      }
      el.push_back({p, ip, sign, skew});
    } while (next_permutation(p.begin(), p.begin() + h) ||
             (s >= 4 && (next_permutation(p.begin() + a, p.begin() + b) ||
                         next_permutation(p.begin() + b, p.begin() + n))));
  }
  // Odd Pfaffian positions use signed principal minors. Both tagged
  // levels therefore carry the determinant character of all positions.
  pair<Key, int> canon(const Graph &g, int om, bool pf,
                       bool only = false) const {
    Key best = g.code(om);
    int sg = 1;
    for (size_t k = 1; k < el.size(); k++) {
      auto &u = el[k];
      auto &p = u.p;
      int j0 = om < 0 ? -1 : u.ip[om];
      if (only && j0 > om)
        continue;
      Key a = j0 + 1;
      int f = u.skew * (pf ? u.sign : 1);
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
          int m = g.e(p[i], p[j]);
          if (p[i] > p[j] && (m & 1))
            f = -f;
          a = a * 16 + m;
        }
      if (a < best) {
        if (only)
          return {0, 0};
        best = a;
        sg = f;
      } else if (a == best && sg != f) {
        if (only)
          return {0, 0};
        sg = 0;
      }
    }
    return {best, sg};
  }
  // pf level 1 = Pfaffian, 2 = vector syzygy, 3 = last relation
  void enumerate(int level,
                 const function<void(const Graph &, Key)> &emit) const {
    if (level && (n < 6 || (level > 1 && n < 7)))
      return;
    int total = base + h -
                (level == 1   ? 3
                 : level == 2 ? 4
                 : level == 3 ? 7
                              : 0);
    if (total < 0)
      return;
    bool tagged = n == 7 && (level == 1 || level == 2);
    int bound = tagged ? n : 0;
    for (int om = tagged ? 0 : -1; om < bound; om++) {
      bool skip = false;
      if (tagged)
        for (auto &u : el)
          if (u.ip[om] < om)
            skip = true;
      if (skip)
        continue;
      int rem[7] = {};
      Graph g;
      g.n = n;
      for (int i = 0; i < n; i++) {
        int degree = i < h ? 3 : 1;
        if (level == 1)
          degree -= int(i != om);
        if (level == 2)
          degree -= 1 + int(i == om);
        if (level == 3)
          degree -= 2;
        rem[i] = max(0, degree);
      }
      vector<pair<int, int>> edges;
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
          edges.emplace_back(i, j);
      auto rec = [&](auto &&go, int pos, int left) -> void {
        if (!left) {
          for (int i = 0; i < n; i++)
            if (rem[i] > 0)
              return;
          for (int i = pos; i < (int)edges.size(); i++)
            g.g[edges[i].first][edges[i].second] = 0;
          auto [key, f] = canon(g, om, level == 1 || level == 2, true);
          if (f)
            emit(g, key);
          return;
        }
        if (pos == (int)edges.size())
          return;
        auto [i, j] = edges[pos];
        int lower = j == n - 1 ? max(0, rem[i]) : 0;
        if (pos + 1 == (int)edges.size())
          lower = left;
        for (int m = lower; m <= left; m++) {
          rem[i] -= m;
          rem[j] -= m;
          g.g[i][j] = m;
          int needed = 0;
          for (int k = i; k < n; k++)
            needed += max(0, rem[k]);
          if (needed <= 2 * (left - m))
            go(go, pos + 1, left - m);
          rem[i] += m;
          rem[j] += m;
        }
      };
      rec(rec, 0, total);
    }
  }
  int count(int level) const {
    int k = 0;
    enumerate(level, [&](auto &, Key) { ++k; });
    return k;
  }
};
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
    assert(total < 1000000);
  }
  void put(int i, int val) {
    // Each pivot is used at most once. Keep all additions below INT_MAX.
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
struct Matching {
  array<int, 6> p;
  int omit, sign;
};
vector<Matching> matching[8];
void init() {
  for (int k = 0; k < 16; k++) {
    comb[k][k] = comb[k][0] = 1;
    for (int j = 1; j < k; j++)
      comb[k][j] = comb[k - 1][j] + comb[k - 1][j - 1];
  }
  for (int i = 1; i < mod; i++)
    for (int j = 1; j < mod; j++)
      if (i * j % mod == 1)
        invs[i] = j;
  for (int omit = -1; omit < 7; omit++) {
    int n = omit < 0 ? 6 : 7;
    array<int, 6> p;
    int j = 0;
    for (int i = 0; i < n; i++)
      if (i != omit)
        p[j++] = i;
    do {
      if (p[0] > p[1] || p[2] > p[3] || p[4] > p[5] || p[0] > p[2] ||
          p[2] > p[4])
        continue;
      int sg = (omit >= 0 && omit % 2) ? -1 : 1;
      for (int i = 0; i < 6; i++)
        for (int j = i + 1; j < 6; j++)
          if (p[i] > p[j])
            sg = -sg;
      matching[n].push_back({p, omit, sg});
    } while (next_permutation(p.begin(), p.end()));
  }
  assert(matching[6].size() == 15 && matching[7].size() == 105);
}
void merges(const Graph &g, const Group &source, const Map &col, int shift,
            Row &row) {
  for (int i = 0; i <= source.h; i++)
    for (int j = i + 1; j < g.n; j++) {
      if (g.g[i][j] != 1)
        continue;
      // Return the bracket at position j after removing i.
      int f = i % 2 ? 1 : -1;
      Graph b;
      b.n = g.n - 1;
      for (int k = 0; k < g.n; k++)
        if (k != i)
          for (int l = k + 1; l < g.n; l++)
            if (l != i)
              b.g[k - (k > i)][l - (l > i)] = g.g[k][l];
      int jj = j - 1;
      for (int k = 0; k < g.n; k++)
        if (k != i && k != j) {
          int u = g.e(i, k), v = g.e(j, k);
          f = f * comb[u + v][u] % mod;
          // Pairings crossing the returned slot reverse their order.
          if (i < k && k < j && u % 2)
            f = -f;
          int kk = k - (k > i);
          b.g[min(jj, kk)][max(jj, kk)] = u + v;
        }
      auto [id, sg] = source.canon(b, -1, false);
      if (sg)
        row.emplace_back(shift + col.at(id), f * sg);
    }
}
void pfs(const Graph &g, const Group &target, const Map &pf, Row &row) {
  for (auto &[p, om, sign] : matching[g.n]) {
    if (!g.g[p[0]][p[1]] || !g.g[p[2]][p[3]] || !g.g[p[4]][p[5]])
      continue;
    Graph b = g;
    for (int i = 0; i < 6; i += 2)
      --b.g[p[i]][p[i + 1]];
    auto [key, sg] = target.canon(b, om, true);
    if (sg)
      row.emplace_back(pf.at(key), sign * sg);
  }
}
pair<int, int> calc(int h, int r, int s, int test) {
  Group a(h, r, s, test), b(h + 1, r, s, test);
  Map col, pf;
  a.enumerate(0, [&](const Graph &, Key t) { col.emplace(t, col.size()); });
  b.enumerate(1, [&](const Graph &, Key t) { pf.emplace(t, pf.size()); });
  int rin = a.count(1), r2 = b.count(2), r3 = b.count(3);
  int dim = (int)col.size() - rin;
  int pfrank = (int)pf.size() - r2 + r3;
  Matrix m(col.size() + pf.size());
  vector<vector<Row>> all(125);
  int rows = 0;
  b.enumerate(0, [&](const Graph &g, Key) {
    rows++;
    Row u;
    merges(g, a, col, pf.size(), u);
    pfs(g, b, pf, u);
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
    if (!b.empty()) {
      for (auto &x : b)
        m.add(x);
    }
  int out = m.rank - pfrank;
  cout << h << " " << r << " " << s << " " << test << " " << col.size() << " "
       << rin << " " << rows << " " << pf.size() << " " << r2 << " " << r3
       << " " << m.rank << " " << out << endl;
  return {dim, out};
}
int main(int argc, char **argv) {
  init();
  bool five = argc > 1 && string(argv[1]) == "five";
  if (five)
    base = 9;
  cout << "H V scalar signs source source_pf rows pf syzygies last "
          "augmented_rank outgoing_rank"
       << endl;
  for (int s = five ? 0 : 4; s <= 5; s++) {
    int limit = five ? 1 : min(2, 6 - s);
    for (int r = 0; r <= limit; r++)
      for (int test : {0, 2, 3}) {
        if (s < 4 && test)
          continue;
        if (s == 4 && test == 2)
          continue;
        int prev = 0;
        for (int h = 0; h + r <= limit; h++) {
          auto [n, out] = calc(h, r, s, test);
          assert(n == prev + out);
          prev = out;
        }
      }
  }
}
