// Finite certificate for the degree-five point complex with one (9,9) mark.
// Build: c++ -O3 -std=c++17 diagonal.cpp -o diagonal
// Run: ./diagonal 4 && ./diagonal 5
// See diagonal.md for the coefficient basis and the dual test rows.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;
using Word = uint64_t;
constexpr int P = 1009, width = 9;
int N = 5;
using Row = vector<pair<int, int>>;
using Arr = array<int, 6>;
int inv[P];
int mod(int x) {
  x %= P;
  return x < 0 ? x + P : x;
}
// Each retained pivot belongs to the tested row span. A discarded residual
// can only reduce the lower bound. The automorphism pass has no discards.
struct Elim {
  vector<Row> A;
  int rank = 0, dropped = 0, entries = 0, peak = 0;
  long long nr = 0;
  int cap = 32;
  void add(Row &r) {
    if (r.empty())
      return;
    ++nr;
    sort(r.begin(), r.end());
    int len = 0;
    for (int i = 0; i < (int)r.size();) {
      int j = i, z = 0;
      while (j < (int)r.size() && r[j].first == r[i].first) {
        z = mod(z + r[j].second);
        j++;
      }
      if (mod(z))
        r[len++] = {r[i].first, mod(z)};
      i = j;
    }
    r.resize(len);
    static Row nxt;
    int steps = 0;
    while (!r.empty()) {
      if ((int)r.size() > cap || ++steps > 500) {
        dropped++;
        return;
      }
      int col = r.front().first;
      auto &a = A[col];
      if (a.empty() || a.size() > r.size()) {
        int f = inv[r.front().second];
        for (auto &p : r)
          p.second = p.second * f % P;
        rank += a.empty();
        entries += (int)r.size() - (int)a.size();
        peak = max(peak, (int)r.size());
        Row s(r);
        r = a;
        a.swap(s);
        if (r.empty())
          return;
      }
      nxt.clear();
      int f = P - r.front().second;
      size_t i = 1, j = 1;
      while (i < r.size() || j < a.size()) {
        if (j == a.size() || (i < r.size() && r[i].first < a[j].first))
          nxt.push_back(r[i++]);
        else {
          int v = a[j].second * f, c = a[j].first;
          j++;
          if (i < r.size() && r[i].first == c) {
            v += r[i].second;
            i++;
          }
          if (v % P)
            nxt.push_back({c, v % P});
        }
      }
      nxt.swap(r);
    }
  }
};
Elim el;
struct Table {
  Word w = 0;
  Arr c{}, nu{};
};
int pair_id[6][6];
int ncol = 0;

int leftc[16], rightc[16], ori[16];
Arr tri[16];
vector<Table> tables;
unordered_map<Word, int> tabids;
int sign(Arr a, int n) {
  int s = 1;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (a[i] > a[j])
        s = -s;
  return s;
}
int code(Arr f, int n) {
  int k = 0;
  for (int i = 0; i < n; i++)
    k = 6 * k + f[i];
  return k;
}
Word wcol(int c) { return Word(1) << (4 * c); }
bool has(Word w, int c) { return (w >> (4 * c)) & 15; }
// Label a minor by the omitted pair, using a dummy index 4 for four slots.
// The orientation converts the complementary variable to the ordered minor.
void build(int m) {
  ncol = 0;
  for (int i = 0; i < m; i++)
    for (int j = i + 1; j <= (m == 4 ? m : m - 1); j++) {
      if (m == 4 && j != m)
        continue;
      int c = ncol++;
      leftc[c] = i;
      rightc[c] = j;
      pair_id[i][j] = pair_id[j][i] = c;
      ori[c] = m == 4 ? (i % 2 == 0 ? 1 : -1) : ((i + j) % 2 ? 1 : -1);
      int u = 0;
      for (int k = 0; k < m; k++)
        if (k != i && k != j)
          tri[c][u++] = k;
    }
}
// Semistandard tableaux, packed as four-bit multiplicities of columns.
void words(Table t, int dep, int lo, int lowright) {
  if (dep == width) {
    for (int i = 0; i < N; i++)
      t.nu[i] = width - t.c[i];
    tabids[t.w] = tables.size();
    tables.push_back(t);
    return;
  }
  for (int k = lo; k < ncol; k++)
    if (rightc[k] >= lowright) {
      Table a = t;
      a.w += wcol(k);
      ++a.c[leftc[k]];
      if (rightc[k] < N)
        ++a.c[rightc[k]];

      words(a, dep + 1, k, rightc[k]);
    }
}
struct Graph {
  Arr f{}, deg{};
  vector<int> ids;
};
struct Canon {
  int id = 0;
  Arr p{};
  int parity = 0;
};
Canon perms[50000];
vector<Graph> graphs;
int unknown = 0;
Arr transform(Arr f, Arr p, int n) {
  Arr a{};
  for (int i = 0; i < n; i++)
    a[p[i]] = p[f[i]];
  return a;
}
Arr identity() { return {0, 1, 2, 3, 4, 5}; }
template <class Func> void allgraphs(int n, Func fn, bool duplicate = false) {
  Arr f{};
  function<void(int)> loop = [&](int i) {
    if (i == n) {
      fn(f);
      return;
    }
    int base = duplicate && i == n - 1 ? 0 : i;
    for (int j = 0; j < n - duplicate; j++)
      if (j != base) {
        f[i] = j;
        loop(i + 1);
      }
  };
  loop(0);
}
// Orbit representatives of loopless functional graphs and the Taylor cutoff.
void setup() {
  build(N);
  words({}, 0, 0, 0);
  allgraphs(N, [&](Arr f) {
    if (perms[code(f, N)].parity)
      return;
    Graph g;
    g.f = f;
    for (int i = 0; i < N; i++)
      g.deg[f[i]]++;
    for (auto &t : tables) {
      bool ok = true;
      for (int i = 0; i < N; i++)
        if (t.nu[i] + g.deg[i] < 2)
          ok = false;
      g.ids.push_back(ok ? unknown++ : -1);
    }
    Arr p = identity();
    do {
      Arr b = transform(f, p, N);
      Arr ip{};
      for (int i = 0; i < N; i++)
        ip[p[i]] = i;
      perms[code(b, N)] = {(int)graphs.size(), ip, sign(p, N)};
    } while (next_permutation(p.begin(), p.begin() + N));
    graphs.push_back(g);
  });
  el.A.resize(unknown);
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  cout << "n=" << N << " tables=" << tables.size()
       << " graphs=" << graphs.size() << " unknown=" << unknown << endl;
}
unordered_map<Word, Row> cache_straight;
// The Pluecker straightening identity [il][jk] = [ik][jl] - [ij][kl].
const Row &straight(Word w) {
  auto a = cache_straight.find(w);
  if (a != cache_straight.end())
    return a->second;
  auto f = tabids.find(w);
  if (f != tabids.end())
    return cache_straight.emplace(w, Row{{f->second, 1}}).first->second;
  for (int x = 0; x < ncol; x++)
    if (has(w, x))
      for (int y = x + 1; y < ncol; y++)
        if (has(w, y) && rightc[x] > rightc[y]) {
          int i = leftc[x], l = rightc[x], j = leftc[y], k = rightc[y];
          assert(i < j && j < k && k < l);
          Word t = w - wcol(x) - wcol(y);
          const auto &r =
              straight(t + wcol(pair_id[i][k]) + wcol(pair_id[j][l]));
          const auto &s =
              straight(t + wcol(pair_id[i][j]) + wcol(pair_id[k][l]));
          map<int, int> o;
          for (auto [c, v] : r)
            o[c] += v;
          for (auto [c, v] : s)
            o[c] -= v;
          Row z;
          for (auto [c, v] : o)
            if (mod(v))
              z.emplace_back(c, mod(v));
          return cache_straight.emplace(w, std::move(z)).first->second;
        }
  assert(false);
  abort();
}
void append(Row &v, int id, Word w, int z) {
  auto &g = graphs[id];
  for (auto [t, h] : straight(w)) {
    int k = g.ids[t];
    if (k >= 0)
      v.emplace_back(k, mod(h * z));
  }
}
// The alternating sign cancels the ninth power of the complementary
// orientation. Only signs from reversing a two-index column remain.
void autos() {
  Row r;
  for (int id = 0; id < (int)graphs.size(); id++) {
    auto &g = graphs[id];
    Arr p = identity();
    while (next_permutation(p.begin(), p.begin() + N)) {
      if (transform(g.f, p, N) != g.f)
        continue;
      for (int k = 0; k < (int)tables.size(); k++) {
        if (g.ids[k] < 0)
          continue;
        auto w = tables[k].w;
        Word h = 0;
        int z = 1;
        for (int c = 0; c < ncol; c++) {
          int n = (w >> (4 * c)) & 15;
          if (!n)
            continue;
          int i = p[leftc[c]], j = N == 4 ? 4 : p[rightc[c]];
          if (i > j && (n % 2))
            z = -z;
          h += n * wcol(pair_id[i][j]);
        }
        r.clear();
        r.emplace_back(g.ids[k], 1);
        append(r, id, h, -z);
        el.add(r);
      }
    }
  }
  cout << "auto-rank " << el.rank << " dimension " << unknown - el.rank
       << " entries " << el.entries << endl;
}
struct Term {
  int id, coeff, td;
  Arr positions;
};
vector<Term> terms;
int base(int i) { return N == 5 && i == 5 ? 0 : i; }
int deg(int i) { return i == 5 && N == 5; }
// Fix X_a dual to p_{g[a]}. In a bracket term the removed vector s acts
// on the other momentum v. Enumerate all source contractions that survive.
// Count powers from p_5 = t p_0 independently of the determinant factors.
void merge(Arr g, int i, int j) {
  // resulting slot 0 represents [X_i,X_j], slots 1.. ordered others
  Arr loc{};
  int h = 1;
  for (int k = 0; k <= N; k++)
    if (k != i && k != j)
      loc[k] = h++;
  for (int idx = 0; idx < 2; idx++) {
    int s = idx ? j : i, v = idx ? i : j;
    if (g[s] != base(v))
      continue;
    int z = (i + j + idx) % 2 ? -1 : 1;
    Arr f{};
    function<void(int, int)> walk = [&](int a, int power) {
      if (a > N) {
        auto &can = perms[code(f, N)];
        assert(can.parity);
        Term t{can.id, z * can.parity, power, {}};
        for (int k = 0; k <= N; k++)
          t.positions[k] = can.p[loc[k]];
        terms.push_back(t);
        return;
      }
      if (a == s) {
        walk(a + 1, power);
        return;
      }
      for (int b = 0; b <= N; b++) {
        if (g[a] != base(b) || loc[b] == loc[a])
          continue;
        f[loc[a]] = loc[b];
        walk(a + 1, power + deg(b));
      }
    };
    walk(0, deg(v));
  }
}
void makeTerms(Arr g) {
  terms.clear();
  for (int i = 0; i <= N; i++)
    for (int j = i + 1; j <= N; j++)
      merge(g, i, j);
}
pair<int, int> complement(int a, int b, int c) {
  if (a == b || a == c || b == c)
    return {-1, 0};
  int i = 0;
  while (i == a || i == b || i == c)
    i++;
  int j = i + 1;
  while (j == a || j == b || j == c)
    j++;
  assert(i < N && j <= (N == 4 ? 4 : N - 1));
  int k = pair_id[i][j];
  return {k, ori[k] * (((a > b) + (a > c) + (b > c)) % 2 ? -1 : 1)};
}
struct Op {
  int col1, col2, z1, z2;
};
struct Compiled {
  Term t;
  Op ops[10];
};
vector<Compiled> cmp_terms;
Arr inTri[10];
// Transpose the momentum substitution on dual three-row minors.
void compileTerms() {
  cmp_terms.clear();
  for (auto &t : terms) {
    Compiled v{};
    v.t = t;
    for (int k = 0; k < 10; k++) {
      auto &x = inTri[k];
      auto &op = v.ops[k];
      auto f = [&](bool dual) {
        return complement(t.positions[dual ? 5 : x[0]], t.positions[x[1]],
                          t.positions[x[2]]);
      };
      auto [a, z] = f(false);
      op = {a, -1, z * x[3], 0};
      if (N == 5 && x[0] == 0) {
        auto [b, w] = f(true);
        op.col2 = b;
        op.z2 = w * x[3];
      }
    }
    cmp_terms.push_back(v);
  }
}
int testq[width][2];
// The two nonzero images of a minor come with powers 0 and 1. Collect
// the requested coefficient, retaining multiplicities of repeated columns.
void project(const Table &t, int requested, Row &row) {
  for (auto &v : cmp_terms) {
    int need = requested - v.t.td;
    if (need < 0)
      continue;
    Word w = 0;
    int z = v.t.coeff;
    int k = 0;
    for (int c = 0; c < 10; c++) {
      int n = (t.w >> (4 * c)) & 15;
      if (!n)
        continue;
      auto &a = v.ops[c];
      if (!a.z1 && !a.z2) {
        z = 0;
        break;
      }
      if (!a.z2) {
        w += n * wcol(a.col1);
        if (a.z1 < 0 && n % 2)
          z = -z;
      } else if (!a.z1) {
        w += n * wcol(a.col2);
        if (a.z2 < 0 && n % 2)
          z = -z;
        need -= n;
      } else
        for (int i = 0; i < n; i++) {
          testq[k][0] = (a.col1 + 1) * a.z1;
          testq[k][1] = (a.col2 + 1) * a.z2;
          k++;
        }
    }
    if (!z || need < 0 || need > k)
      continue;
    if (!k) {
      append(row, v.t.id, w, z);
      continue;
    }
    for (int mask = 0; mask < (1 << k); mask++)
      if (__builtin_popcount(mask) == need) {
        Word u = w;
        int r = z;
        for (int i = 0; i < k; i++) {
          int val = testq[i][(mask >> i) & 1];
          u += wcol(abs(val) - 1);
          if (val < 0)
            r = -r;
        }
        append(row, v.t.id, u, r);
      }
  }
}
void report() {
  cout << "rows " << el.nr << " rank " << el.rank << " null "
       << unknown - el.rank << " entries " << el.entries << " dropped "
       << el.dropped << " peak " << el.peak << " cache "
       << cache_straight.size() << endl;
}
int main(int argc, char **argv) {
  if (argc != 2 || (atoi(argv[1]) != 4 && atoi(argv[1]) != 5))
    return 2;
  build(5);
  copy(tri, tri + 10, inTri);
  for (int i = 0; i < 10; i++)
    inTri[i][3] = ori[i];
  // Input dual tests on five independent momenta use the same degree-nine
  // Plucker tableaux.
  N = 5;
  words({}, 0, 0, 0);
  auto test = tables;
  tabids.clear();
  tables.clear();
  N = atoi(argv[1]);
  setup();
  auto oldcap = el.cap;
  el.cap = 10000;
  autos();
  el.cap = oldcap;
  if (el.dropped || unknown != (N == 4 ? 1283 : 181936) ||
      el.rank != (N == 4 ? 541 : 61728))
    return 3;
  vector<Arr> programs;
  set<int> seen;
  allgraphs(
      N + 1,
      [&](Arr g) {
        int k = code(g, N + 1);
        if (seen.count(k))
          return;
        Arr p = identity();
        do {
          Arr f = transform(g, p, N + 1);
          seen.insert(code(f, N + 1));
        } while (next_permutation(p.begin() + (N == 5), p.begin() + 5));
        programs.push_back(g);
      },
      N == 5);
  sort(programs.begin(), programs.end(), [](Arr g, Arr h) {
    if ((count(g.begin(), g.end(), 0) > 0) !=
        (count(h.begin(), h.end(), 0) > 0))
      return count(g.begin(), g.end(), 0) == 0;
    return g < h;
  });
  cout << "program count " << programs.size() << endl;

  // It suffices to test degrees two and four in the repeated covector.
  // In degree four a single assignment of vector polarizations suffices.
  for (int r : (N == 4 ? vector<int>{0} : vector<int>{2, 4})) {
    for (auto g : programs) {
      if (r == 4)
        el.cap = 256;
      if (r == 4 && g != Arr{1, 0, 0, 0, 2, 2})
        continue;
      if (r == 4) {
        cout << "degree 4 assignment ";
        for (int b : g)
          cout << b;
        cout << endl;
      }
      Arr incoming{};
      for (int i = 0; i <= N; i++)
        incoming[g[i]]++;
      makeTerms(g);
      compileTerms();
      Row row;
      for (auto &t : test) {
        bool ok = true;
        for (int i = N == 4 ? 0 : 1; i < 5; i++)
          if (t.nu[i] + incoming[i] < 2)
            ok = false;
        if (!ok)
          continue;
        if (N == 5 && t.nu[0] + incoming[0] - r < 2)
          continue;
        row.clear();
        project(t, r, row);
        el.add(row);
      }
    }
    cout << "degree " << r << " ";
    report();
  }
  return (unknown - el.rank == (N == 4 ? 2 : 740)) ? 0 : 4;
}
