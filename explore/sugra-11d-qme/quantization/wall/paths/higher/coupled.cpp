// Matrix on the locus of four independent mixed columns. Conventions of
// frame.py.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using U = uint64_t;
using I = uint32_t;
static int pop(I x) { return __builtin_popcount(x); }
static int sign(int x) { return (x & 1) ? -1 : 1; }
static int first(I x) { return __builtin_ctz(x); }
static int ht(int i) { return (i == 3) - (i == 1); }
struct Term {
  U D = 0;
  I H = 0, T = 0;
  U key() const {
    // Stars and bars for ten multiplicities.
    U v = 0;
    int s = 0;
    for (int a = 0; a < 10; ++a) {
      s += (D >> (4 * a)) & 15;
      v |= U(1) << s;
      ++s;
    }
    assert(s <= 21 && H < 4096 && T < (I(1) << 25));
    return v << 37 | U(T) << 12 | H;
  }
  int word(int i) const { return (T >> (5 * i)) & 31; }
  int mult(int i) const { return (D >> (4 * i)) & 15; }
};
int pairid[5][5], pm[10], wt[32], holeswt[4096];
const int hc[4][2][3] = {{{0, 0, 0}, {0, 0, 0}},
                         {{2, 1, 2}, {1, 2, -2}},
                         {{1, 3, 1}, {3, 1, -1}},
                         {{2, 3, -2}, {3, 2, 2}}};
void init() {
  for (int i = 0, k = 0; i < 5; ++i)
    for (int j = i + 1; j < 5; ++j, ++k) {
      pairid[i][j] = pairid[j][i] = k;
      pm[k] = (1 << i) + (1 << j);
    }
  for (int r = 0; r < 32; ++r)
    for (int i = 0; i < 5; ++i)
      if ((r >> i) & 1)
        wt[r] += ht(i);
  for (int r = 0; r < 4096; r++)
    for (int k = 0; k < 12; k++)
      if ((r >> k) & 1)
        holeswt[r] -= ht(k / 3 + 1) + ht(k % 3 + 1);
}
struct Space {
  int n, m, d, weight;
  vector<int> L;
  vector<Term> terms;
  int slack() const { return d + (int)L.size() - n; }
  void dwords(Term f, int a, int deg, int cost, int w) {
    if (a == 10) {
      if (deg || cost || w != weight)
        return;
      terms.push_back(f);
      return;
    }
    int c = 1 - (pm[a] >> 4), ww = wt[pm[a]];
    for (int i = 0; i <= deg && c * i <= cost; i++) {
      Term z = f;
      z.D += U(i) << (4 * a);
      dwords(z, a + 1, deg - i, cost - c * i, w + ww * i);
    }
  }
  void marks(Term f, int k, int cost, int w) {
    if (k == (int)L.size()) {
      dwords(f, 0, d, cost, w);
      return;
    }
    for (int r = 0; r < 32; r++)
      if (pop(r) == L[k] && cost >= 1 - (r >> 4)) {
        Term z = f;
        z.T |= I(r) << (5 * k);
        marks(z, k + 1, cost - 1 + (r >> 4), w + wt[r]);
      }
  }
  void fill() {
    if (slack() < 0 || m < 0 || d < 0)
      return;
    for (int r = 0; r < 4096; r++)
      if (pop(r) == m && pop(r >> 9) <= slack()) {
        Term z;
        z.H = r;
        marks(z, 0, slack() - pop(r >> 9), holeswt[r]);
      }
  }
};
template <class F> void addH(Term y, int i, int u, int c, const F &emit) {
  if (i == 0) {
    for (auto &v : hc[u]) {
      I bit = I(1) << (3 * (v[0] - 1) + v[1] - 1);
      if (y.H & bit)
        continue;
      Term z = y;
      z.H |= bit;
      emit(z, c * v[2] * sign(pop(y.H & (bit - 1))));
    }
    return;
  }
  I bit = I(1) << (3 * (i - 1) + u - 1);
  if (y.H & bit)
    return;
  y.H |= bit;
  emit(y, c * sign(pop(y.H & (bit - 1))));
}
template <class F>
void step(const Term &x, int a, int b, int n, int c, const F &emit) {
  if (a == b) {
    assert(a);
    int t = n + pop((x.H >> (3 * (a - 1))) & 7);
    for (int k = 0; k < 10; k++)
      if (pm[k] & (1 << a))
        t -= x.mult(k);
    for (int k = 0; k < 5; k++)
      t -= (x.word(k) >> a) & 1;
    if (t)
      emit(x, c * t);
    return;
  }
  if (a > 0)
    for (I mask = x.H & (I(7) << (3 * (a - 1))); mask; mask &= mask - 1) {
      int k = first(mask);
      Term y = x;
      y.H ^= I(1) << k;
      addH(y, b, 1 + k % 3, c * sign(pop(y.H & ((I(1) << k) - 1))), emit);
    }
  int low = (1 << min(a, b)), high = (1 << max(a, b)), between = high - 2 * low;
  for (int i = 0; i < 5; i++)
    if (i != a && i != b) {
      int j = pairid[b][i], count = x.mult(j);
      if (!count)
        continue;
      Term y = x;
      y.D += (U(1) << (4 * pairid[a][i])) - (U(1) << (4 * j));
      emit(y, -c * count * sign(pop(pm[j] & between)));
    }
  for (int i = 0; i < 5; ++i) {
    int r = x.word(i);
    if (((r >> b) & 1) && !((r >> a) & 1)) {
      Term y = x;
      y.T ^= I(low + high) << (5 * i);
      emit(y, -c * sign(pop(r & between)));
    }
  }
}
template <class F> void up(const Term &x, int n, const F &emit) {
  for (int b : {1, 2}) {
    int a = b + 1, c = b == 1 ? -1 : 2;
    step(x, a, b, n, c, emit);
    for (I mask = x.H; mask; mask &= mask - 1) {
      int k = first(mask);
      if (k % 3 + 1 != a)
        continue;
      Term y = x;
      y.H ^= I(1) << k;
      addH(y, k / 3 + 1, b, c * sign(pop(y.H & ((I(1) << k) - 1))), emit);
    }
  }
}
template <class F> void diff(const Term &x, int n, const F &emit) {
  for (int u = 1; u <= 3; ++u)
    for (int j = 0; j < 5; ++j)
      step(x, u, j, n, 1, [&](Term y, int c) {
        for (int i = 0; i < 5; ++i)
          if (i != j) {
            Term z = y;
            z.D += U(1) << (4 * pairid[i][j]);
            addH(z, i, u, i > j ? -c : c, emit);
          }
      });
}

struct Field {
  int p;
  vector<int> inv;
  explicit Field(int mod) : p(mod), inv(p) {
    assert(p == 997 || p == 1009);
    inv[1] = 1;
    for (int i = 2; i < p; i++)
      inv[i] = p - p / i * inv[p % i] % p;
  }
};
using Row = vector<I>;
I entry(int col, int value) {
  assert(col >= 0 && col < (1 << 22) && value > 0 && value < 1024);
  return (I(col) << 10) + value;
}
int col(I x) { return x >> 10; }
int val(I x) { return x & 1023; }
struct Sparse {
  Field f;
  vector<Row> piv;
  int n, rank = 0;
  long nz = 0;
  explicit Sparse(int width, int p) : f(p), piv(width), n(width) {}
  bool feed(Row &v, int lim) {
    Row tmp;
    while (!v.empty()) {
      auto &u = piv[col(v[0])];
      if (u.empty()) {
        int z = f.inv[val(v[0])];
        for (I &e : v)
          e = entry(col(e), val(e) * z % f.p);
        nz += v.size();
        u = std::move(v);
        ++rank;
        v.clear();
        return true;
      }
      if ((int)v.size() + (int)u.size() > lim)
        return false;
      int z = f.p - val(v[0]);
      tmp.clear();
      tmp.reserve(v.size() + u.size());
      size_t i = 1, j = 1;
      while (i < v.size() || j < u.size()) {
        if (j == u.size() || (i < v.size() && col(v[i]) < col(u[j])))
          tmp.push_back(v[i++]);
        else {
          int k = col(u[j]), t = z * val(u[j++]);
          if (i < v.size() && col(v[i]) == k)
            t += val(v[i++]);
          t %= f.p;
          if (t)
            tmp.push_back(entry(k, t));
        }
      }
      tmp.swap(v);
    }
    return true;
  }
  void reduce(vector<Row> &rows, int maxlim = 256) {
    for (int limit = 8; limit <= maxlim && rank < n; limit *= 2) {
      stable_sort(rows.begin(), rows.end(), [](const Row &x, const Row &y) {
        return x.size() < y.size();
      });
      size_t k = 0;
      for (size_t i = 0; i < rows.size(); ++i) {
        if (!feed(rows[i], limit)) {
          if (k < i)
            rows[k] = std::move(rows[i]);
          k++;
        }
      }
      rows.resize(k);
      if (!k)
        break;
    }
  }
  // Compose the pivot equations, then substitute into every untested row.
  void close(vector<Row> &rows, int goal = 0) {
    if (rank == n || rows.empty())
      return;
    int k = n - rank;
    vector<int> free;
    for (int i = 0; i < n; i++)
      if (piv[i].empty())
        free.push_back(i);
    vector<int> a(k);
    vector<Row> exp(n);
    auto project = [&](const Row &v, int pos, bool neg) {
      int counts = 0;
      int start = k, finish = -1;
      for (int i = pos; i < (int)v.size(); i++) {
        auto &r = exp[col(v[i])];
        if (r.empty())
          continue;
        start = min(start, col(r.front()));
        finish = max(finish, col(r.back()));
        int z = neg ? f.p - val(v[i]) : val(v[i]);
        for (I e : r)
          a[col(e)] += z * val(e);
        if (++counts % 500 == 0)
          for (int j = start; j <= finish; ++j)
            a[j] %= f.p;
      }
      Row r;
      for (int j = start; j <= finish; ++j) {
        int x = a[j] % f.p;
        a[j] = 0;
        if (x)
          r.push_back(entry(j, x));
      }
      return r;
    };

    int idx = k;
    for (int i = n - 1; i >= 0; i--) {
      if (piv[i].empty())
        exp[i].push_back(entry(--idx, 1));
      else
        exp[i] = project(piv[i], 1, true);
    }
    Sparse tail(k, f.p);
    size_t processed = 0;
    int stop = max(k / 2, 64);
    for (auto &v : rows) {
      auto u = project(v, 0, false);
      if (!u.empty())
        tail.feed(u, 2 * k + 1);
      ++processed;
      if (tail.rank + rank + goal >= n || tail.rank >= stop)
        break;
    }
    for (int i = 0; i < k; ++i)
      if (!tail.piv[i].empty()) {
        auto &r = piv[free[i]];
        for (I e : tail.piv[i])
          r.push_back(entry(free[col(e)], val(e)));
        nz += r.size();
        ++rank;
      }
    rows.erase(rows.begin(), rows.begin() + processed);
  }
};
struct Triplet {
  U key;
  int col, v;
};
struct System {
  int p;
  vector<Triplet> triples;
  vector<Row> rows;
  void put(int i, U tag, Term x, int c) {
    triples.push_back({(tag << 58) | x.key(), i, c});
  }
  void finish() {
    sort(triples.begin(), triples.end(),
         [](const Triplet &x, const Triplet &y) {
           return tie(x.key, x.col) < tie(y.key, y.col);
         });
    for (size_t i = 0; i < triples.size();) {
      U k = triples[i].key;
      Row v;
      while (i < triples.size() && triples[i].key == k) {
        int j = triples[i].col, c = 0;
        do {
          c += triples[i++].v;
        } while (i < triples.size() && triples[i].key == k &&
                 triples[i].col == j);
        c %= p;
        if (c < 0)
          c += p;
        if (c)
          v.push_back(entry(j, c));
      }
      if (!v.empty())
        rows.push_back(std::move(v));
    }
    vector<Triplet>().swap(triples);
  }
  void equations(const Space &s, string ops, int off = 0) {
    for (char op : ops) {
      for (size_t i = 0; i < s.terms.size(); i++) {
        const auto &x = s.terms[i];
        auto out = [&](Term y, int c) { put(i + off, 0, y, c); };
        if (op == 'd')
          diff(x, s.n, out);
        if (op == 'u')
          up(x, s.n, out);
        if (op == 's' && s.slack() > 0)
          for (int j = 0; j < 4; j++)
            step(x, 4, j, s.n, 1,
                 [&](Term y, int c) { put(i + off, j, y, c); });
      }
      finish();
    }
  }
  void mixed(const Space &s, const Space &z, bool wedge) {
    int slot = (int)s.L.size();
    for (size_t k = 0; k < s.terms.size(); ++k) {
      Term f = s.terms[k];

      for (int i = 0; i < 5; i++) {
        Term a = f;
        int c = 1;
        if (wedge) {
          int j = first(f.word(0));
          if (i == j)
            continue;
          a.T |= I(1) << i;
          c = sign(i > j);
        } else {
          a.T |= I(1) << (5 * slot + i);
        }
        addH(a, i, 1, c, [&](Term t, int c) { put(k, 0, t, c); });
      }
    }
    for (size_t k = 0; k < z.terms.size(); ++k)
      diff(z.terms[k], z.n,
           [&](Term t, int c) { put(s.terms.size() + k, 0, t, c); });
    finish();
  }
};
// Slack-zero monomials all extend. The difference of adjacent weight
// dimensions is the number of highest vectors in the given weight.
int incoming(int p, Space x) {
  x.d--;
  x.m--;
  assert(x.slack() <= 0 && x.terms.empty());
  x.fill();
  int width = x.terms.size();
  System test{p};
  test.equations(x, "d");
  Sparse r(width, p);
  r.reduce(test.rows, 16);
  while (!test.rows.empty() && r.rank < width)
    r.close(test.rows);
  assert(r.rank == width);
  x.weight++;
  x.terms.clear();
  x.fill();
  int highest = width - int(x.terms.size());
  cout << "  incoming weight " << x.weight - 1 << " width " << width << " rank "
       << r.rank << " adjacent " << x.terms.size() << " highest " << highest
       << '\n';
  return highest;
}
void coupled(int p, int m, vector<int> L, int expected, int n = 8,
             bool wedge = false) {
  Space s{n, m, 7, 0, L}, z{n, m, 6, 1, L};
  if (wedge) {
    assert(L[0] == 1);
    z.L[0] = 2;
  } else
    z.L.push_back(1);
  cout << "m " << m << " lengths";
  for (int k : L)
    cout << ' ' << k;
  cout << "\n";
  int a = incoming(p, s), b = incoming(p, z);
  s.fill();
  z.fill();
  System sys{p};
  sys.equations(s, "usd");
  sys.equations(z, "us", s.terms.size());
  sys.mixed(s, z, wedge);
  Sparse r(s.terms.size() + z.terms.size(), p);
  r.reduce(sys.rows, 16);
  assert(r.rank <= r.n - a - b);
  while (!sys.rows.empty() && r.rank < r.n - a - b)
    r.close(sys.rows, a + b);
  cout << "  sources " << s.terms.size() << ' ' << z.terms.size()
       << " joint rank " << r.rank << " quotient " << r.n - a - b - r.rank
       << endl;
  assert(r.rank == expected && r.n - a - b == r.rank);
}
int main(int argc, char **argv) {
  init();
  for (int p : {1009, 997}) {
    cout << "prime " << p << '\n';
    if (argc == 2 && string(argv[1]) == "scalar") {
      coupled(p, 3, {1}, 15204, 7, true);
      coupled(p, 2, {2}, 29820, 7);
      continue;
    }
    assert(argc == 1);
    coupled(p, 2, {2, 4}, 119962);
    coupled(p, 3, {1, 4}, 93418);
  }
}
