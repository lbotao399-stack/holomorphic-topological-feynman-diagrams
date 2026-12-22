#include "../eight-transport/brackets.hpp"
#include <climits>
#include <unordered_map>
namespace five {
// Basis tuple. Byte 0 holds the active polarization, the next entries
// denote fields. Byte 7 is the high byte of a quartic label when present.
using A = array<unsigned char, 8>;
using Index = unordered_map<uint64_t, int>;
uint64_t key(A a) {
  uint64_t r = 0;
  for (auto v : a)
    r = (r << 8) | v;
  return r;
}
struct List {
  vector<A> v;
  Index id;
  void start(int s = 0) {
    id.clear();
    id.reserve(v.size());
    for (auto a : v)
      id.emplace(key(a), s++);
  }
  void emit(Row &r, A a, int z) const { r.emplace_back(id.at(key(a)), z); }
};
int chi(W w) { return -w[0] - w[1]; }
bool pot = false;
int threshold() { return pot ? 8 : 7; }
void place(const List &l, Row &r, A a, int z, int n) {
  for (int j = 2; j <= n; j++)
    for (int i = j; i > 1; i--) {
      if (a[i] == a[i - 1])
        return;
      if (a[i] > a[i - 1])
        break;
      swap(a[i], a[i - 1]);
      z = -z;
    }
  l.emit(r, a, z);
}
template <class F> void unitop(A a, int j, int z, int d, int n, F f) {
  if (j == 4)
    f(a, 2 * d * z);
  for (int t = 1; t <= n; t++)
    for (auto [i, k] : act[j][a[t]]) {
      A b = a;
      b[t] = i;
      f(b, z * k);
    }
  // Active contracted polarization. Vector must remain horizontal, potential
  // can be vertical at an intermediate correction.
  if (pot && a[0] == 4) {
    a[0] = j;
    f(a, -2 * z);
  }
}
void diff(const List &l, Row &r, A a, int x, int z, int d, int n) {
  auto emit = [&](A b, int q) {
    if (b[0] != 4)
      place(l, r, b, q, n);
  };
  auto mon = [&](int i, int j, int k, int h) {
    if (i == 4) {
      unitop(a, k, h, d, n, [&](A b, int q) { unitop(b, j, q, d, n, emit); });
      if (i == j)
        unitop(a, k, -2 * h, d, n, emit);
    }
    if (!pot) {
      if (i == 4)
        return;
      auto b = a;
      b[0] = i;
      if (a[0] == j)
        unitop(b, k, -2 * h, d, n, emit);
      if (a[0] == k)
        unitop(b, j, -2 * h, d, n, emit);
    } else if (i == a[0]) {
      auto b = a;
      b[0] = j;
      unitop(b, k, 2 * h, d, n, emit);
      b[0] = k;
      unitop(b, j, 2 * h, d, n, emit);
    }
  };
  auto [i, j, k] = qbs[x];
  mon(i, j, k, 2 * z);
  if (i == j)
    mon(k, k, k, -z);
  if (i == k)
    mon(j, j, j, -z);
}
A omit(A a, int i, int j = 0, int start = 1) {
  A b{};
  b[0] = a[0];
  for (int k = 1; k < 7; k++)
    if (k != i && k != j)
      b[start++] = a[k];
  return b;
}
void row(A a, int n, const List *l, const List &v, Row &r, int d) {
  r.clear();
  for (int i = 1; i <= n; i++) {
    if (l)
      diff(*l, r, omit(a, i), a[i], i % 2 ? 1 : -1, d, n - 1);
    for (int j = i + 1; j <= n; j++) {
      A b = omit(a, i, j, 2);
      for (auto [c, z] : QQ[a[i]][a[j]]) {
        b[1] = c;
        v.emit(r, b, (i + j) % 2 ? z : -z);
      }
    }
  }
}
int size(const List &l) { return int(l.v.size()); }
using T = array<int, 5>;
int charge(T t) { return -t[0] - t[1]; }
T weight(W w, int k) {
  T t{};
  copy(w.begin(), w.end(), t.begin());
  t[4] = -k - accumulate(w.begin(), w.end(), 0);
  return t;
}
using pairrow = pair<Row, Row>;
// Return modular cycles, preserving the row operations that produced them.
vector<Row> nullmod(List &l, List &dst, int k) {
  int n = size(l), m = size(dst);
  vector<pairrow> piv(m);
  vector<Row> ret;
  vector<pair<int, int>> lengths;
  Row temp;
  for (int i = 0; i < n; i++) {
    row(l.v[i], k, nullptr, dst, temp, 0);
    lengths.emplace_back(temp.size(), i);
  }
  sort(lengths.begin(), lengths.end());
  int rank = 0;

  auto update = [](Row &a, const Row &b, int z) {
    static Row r;
    r.clear();
    size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
      int p = i < a.size() ? a[i].first : INT_MAX,
          q = j < b.size() ? b[j].first : INT_MAX;
      int w = 0;
      if (p <= q)
        w += a[i++].second;
      if (q <= p)
        w += z * b[j++].second;
      if (w % P)
        r.emplace_back(min(p, q), w % P);
    }
    a.swap(r);
  };
  for (auto [t, i] : lengths) {
    pairrow r;
    row(l.v[i], k, nullptr, dst, r.first, 0);
    compact(r.first);
    for (auto &h : r.first)
      h.second = mod(h.second);
    r.second.emplace_back(i, 1);
    bool keep = true;
    while (!r.first.empty()) {
      auto &v = piv[r.first[0].first];
      if (v.first.empty() ||
          v.first.size() + v.second.size() > r.first.size() + r.second.size()) {
        int z = inv[r.first[0].second];
        for (auto &p : r.first)
          p.second = p.second * z % P;
        for (auto &p : r.second)
          p.second = p.second * z % P;
        if (v.first.empty()) {
          rank++;
          v = std::move(r);
          keep = false;
          break;
        }
        swap(v, r);
      }
      int z = P - r.first[0].second;
      update(r.first, v.first, z);
      update(r.second, v.second, z);
    }
    if (keep && r.first.empty() && !r.second.empty())
      ret.push_back(std::move(r.second));
  }
  sort(ret.begin(), ret.end(),
       [](auto &r, auto &s) { return r.size() < s.size(); });
  assert(rank + int(ret.size()) == n);
  vector<int64_t> check(m);
  Row r;
  for (auto &v : ret) {
    vector<int> ids;
    for (auto [i, z] : v) {
      row(l.v[i], k, nullptr, dst, r, 0);
      for (auto [j, a] : r) {
        check[j] += z * a;
        ids.push_back(j);
      }
    }
    for (int j : ids) {
      assert(!mod(check[j]));
      check[j] = 0;
    }
  }
  return ret;
}
using Label = pair<int, int>;
using Chain = vector<Label>;
// Differential on a normalized exterior chain, including both signatures with
// two units of excess. A quintic appears only in the final target, where raw
// monomial coordinates suffice.
Row boundary(const Chain &src, map<Chain, int> &dst) {
  Row r;
  auto basis = [](int d) -> Basis & { return d == 4 ? D : d == 3 ? C : Q; };
  for (int i = 0; i < int(src.size()); i++)
    for (int j = i + 1; j < int(src.size()); j++) {
      auto [a, x] = src[i];
      auto [b, y] = src[j];
      int deg = a + b - 1;
      auto &A = basis(a), &B = basis(b);
      Row local;
      if (deg <= 4)
        bracket(A, x, B, y, basis(deg), local);
      else {
        assert(deg == 5);
        auto term = [&](Mon u, Mon v, int z) {
          int l = v.p[u.out];
          if (!l)
            return;
          for (int h = 0; h < 5; h++)
            v.p[h] += u.p[h];
          v.p[u.out]--;
          local.emplace_back(v.id(), z * l);
        };
        for (auto [u, z] : A.terms[x])
          for (auto [v, t] : B.terms[y]) {
            term(u, v, z * t);
            term(v, u, -z * t);
          }
      }
      for (auto [id, c] : local) {
        Chain t{{deg, id}};
        for (int h = 0; h < int(src.size()); h++)
          if (h != i && h != j)
            t.push_back(src[h]);
        int z = ((i + j) % 2 ? c : -c) * 144 /
                (A.terms[x][0].second * B.terms[y][0].second);
        for (int h = 1; h < int(t.size()); h++)
          for (int g = h; g > 0; g--) {
            if (t[g] == t[g - 1])
              z = 0;
            if (t[g] >= t[g - 1])
              break;
            swap(t[g], t[g - 1]);
            z = -z;
          }
        if (z) {
          auto [it, ins] = dst.emplace(t, dst.size());
          r.emplace_back(it->second, z);
        }
      }
    }
  return r;
}
struct Source {
  List rows, cols;
  vector<Row> rel;
  int a = 0, b = 0, c = 0, d = 0, e = 0, k = 0;
  vector<Chain> third;
};
map<T, Source> seeds[7];
void prep(int n, A a, W w, int placed, int left, int start, int ex,
          int cutoff) {
  if (left < 0 || chi(w) + left * 2 < cutoff)
    return;
  if (!left) {
    T t = weight(w, n);
    if (!is_sorted(t.begin(), t.end()))
      return;
    auto &s = seeds[n][t];
    if (!ex)
      s.rows.v.push_back(a);
    else if (ex == 1)
      s.cols.v.push_back(a);
    else {
      Chain c;
      if (ex == 2)
        c.emplace_back(4, a[1] + 256 * a[7]);
      else {
        c.emplace_back(3, a[1]);
        c.emplace_back(3, a[2]);
      }
      for (int i = ex; i < placed; i++)
        c.emplace_back(2, a[i]);
      s.third.push_back(c);
    }
    return;
  }
  for (int i = start; i < 70; i++) {
    a[placed] = i;
    prep(n, a, w + Q.weight[i], placed + 1, left - 1, i + 1, ex, cutoff);
  }
}
template <class Filter, class Cycles>
void certify(int n, int cutoff, Filter take, Cycles cycles) {
  prep(n, A{}, W{}, 1, n, 0, 0, cutoff);
  for (int i = 0; i < 160; i++) {
    A a{};
    a[1] = i;
    prep(n, a, C.weight[i], 2, n - 2, 0, 1, cutoff);
    for (int j = i + 1; j < 160; j++) {
      a[2] = j;
      prep(n, a, C.weight[i] + C.weight[j], 3, n - 4, 0, 3, cutoff);
    }
  }
  for (int i = 0; i < 315; i++) {
    A a{};
    a[1] = i % 256;
    a[7] = i / 256;
    prep(n, a, D.weight[i], 2, n - 3, 0, 2, cutoff);
  }
  int totals[6]{}, count = 0;
  for (auto &[t, s] : seeds[n]) {
    if (!take(t))
      continue;
    count++;

    assert(s.a == size(s.rows) && s.b == size(s.cols) &&
           s.c == int(s.third.size()));
    s.cols.start();
    map<Chain, int> last;
    vector<Row> rows;
    for (auto &x : s.third)
      rows.push_back(boundary(x, last));
    Sparse low(last.size(), last.size());
    for (auto &x : rows)
      low.add(x);
    assert(low.rank == s.d - s.e);
    map<Chain, int> mid;
    Sparse j(s.c, s.c);
    for (auto a : s.cols.v) {
      Chain x{{3, a[1]}};
      for (int i = 2; i < n; i++)
        x.emplace_back(2, a[i]);
      Row r = boundary(x, mid);
      assert(int(mid.size()) <= s.c);
      j.add(r);
    }
    assert(j.rank == s.c - s.d + s.e);
    cycles(s, t);
    totals[0] += s.a;
    totals[1] += s.b;
    totals[2] += s.c;
    totals[3] += s.d;
    totals[4] += s.e;
    totals[5] += s.k;
  }
  cout << "Degree " << n << " weights " << count << " chains";
  for (int i = 0; i < 6; i++)
    if (i != 4 || totals[i])
      cout << " " << totals[i];
  cout << endl;
}
void start() {
  init();
  int n;
  T t;
  while (cin >> n && n) {
    for (auto &i : t)
      cin >> i;
    auto &s = seeds[n][t];
    cin >> s.a >> s.b >> s.c >> s.d >> s.k;
  }
  for (int l : {4, 5, 6})
    certify(
        l, max(7, 2 * l - 3), [](T) { return true; },
        [l](Source &s, T) {
          s.rel = nullmod(s.rows, s.cols, l);
          assert(int(s.rel.size()) == s.k);
        });
}
using Cycle = vector<pair<A, int>>;
Row E[5][5][70], pre[5][5][70];
void prepare() {
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++)
      if (i != j)
        for (int k = 0; k < 70; k++) {
          Row &r = E[i][j][k];
          for (auto [m, z] : Q.terms[k]) {
            if (m.out == j) {
              Mon y = m;
              y.out = i;
              int g = Q.ids[y.id()];
              if (g >= 0)
                r.emplace_back(g, z);
            }
            if (m.p[i]) {
              Mon y = m;
              y.p[i]--;
              y.p[j]++;
              int g = Q.ids[y.id()];
              if (g >= 0)
                r.emplace_back(g, -z * m.p[i]);
            }
          }
          compact(r);
        }
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++)
      if (i != j)
        for (int k = 0; k < 70; k++)
          for (auto [q, z] : E[i][j][k])
            pre[i][j][q].emplace_back(k, z);
}
int sign(A &a, int last, int start = 1) {
  int z = 1;
  for (int j = start + 1; j <= last; j++)
    for (int i = j; i > start; i--) {
      if (a[i] == a[i - 1])
        return 0;
      if (a[i] > a[i - 1])
        break;
      swap(a[i], a[i - 1]);
      z = -z;
    }
  return z;
}
// Impose the three simple raising equations on the dual array.
void highest(const List &S, Sparse &g, int n) {
  for (int i = 0; i < 3; i++) {
    int j = i + 1;
    map<A, Row> rows;
    int h = 0;
    for (auto a : S.v) {
      if (!pot && a[0] == i) {
        auto b = a;
        b[0] = j;
        rows[b].emplace_back(h, 2);
      }
      if (pot && a[0] == j) {
        auto b = a;
        b[0] = i;
        rows[b].emplace_back(h, -2);
      }
      for (int k = 1; k <= n; k++)
        for (auto [x, z] : pre[i][j][a[k]]) {
          auto b = a;
          b[k] = x;
          int s = sign(b, n);
          if (s)
            rows[b].emplace_back(h, z * s);
        }
      h++;
    }
    for (auto &[k, r] : rows)
      g.add(r);
  }
}
void addterm(Cycle &z, A a, int w, int n) {
  for (int j = 2; j <= n; j++)
    for (int i = j; i > 1; i--) {
      if (a[i] == a[i - 1])
        return;
      if (a[i] > a[i - 1])
        break;
      swap(a[i], a[i - 1]);
      w = -w;
    }
  z.emplace_back(a, mod(w));
}
void actop(Cycle &z, int i, int j, int n) {
  Cycle b;
  for (auto [a, v] : z)
    for (int l = 1; l <= n; l++)
      for (auto [q, w] : E[i][j][a[l]]) {
        A p = a;
        p[l] = q;
        addterm(b, p, w * v, n);
      }
  if (n <= 5 && b.size() > 100) {
    sort(b.begin(), b.end());
    int out = 0;
    for (int i = 0; i < int(b.size());) {
      auto a = b[i].first;
      int64_t v = 0;
      while (i < int(b.size()) && b[i].first == a)
        v += b[i++].second;
      if (v % P)
        b[out++] = {a, int(v % P)};
    }
    b.resize(out);
  }
  z.swap(b);
}
int makeperm(T p, int k) {
  auto [i, j, l] = qbs[k];
  return qid[p[i]][p[j]][p[l]];
}
vector<pair<T, vector<pair<int, int>>>> lifts(T t, int mincharge) {
  vector<pair<T, vector<pair<int, int>>>> u;
  int k = max(mincharge - charge(t), 0);
  for (int r = 0; r <= k; r++) {
    T z = t;
    z[0] -= r;
    z[1] -= k - r;
    z[4] += k;
    vector<pair<int, int>> ops;
    for (int i = 0; i < k; i++)
      ops.emplace_back(i < r ? 0 : 1, 4);
    u.emplace_back(z, ops);
  }
  return u;
}
map<W, List> bands[6];
void enumerate(A a, W w, int placed, int left, int start, bool pair) {
  if (pair ? chi(w) + left * 2 < threshold() : -w[0] + left * 2 < 2)
    return;
  if (!left) {
    if (first(w))
      bands[placed - 1][w].v.push_back(a);
    return;
  }
  for (int i = start; i < 70; i++) {
    a[placed] = i;
    enumerate(a, w + Q.weight[i], placed + 1, left - 1, i + 1, pair);
  }
}
void labels(bool pair = true) {
  for (int n = pair ? 4 : 1; n <= (pair ? 5 : 4); n++) {
    bands[n].clear();
    for (int f = 0; f < 4; f++) {
      A a{};
      a[0] = f;
      W w = unit(f);
      if (pot)
        w[f] = -1;
      enumerate(a, w, 1, n, 0, pair);
    }
  }
}
// Express coordinates on the highest subspace by back substitution.
struct Projection {
  int m;
  vector<vector<int>> expansion;
  Projection(List &L, int n, int dim) : m(dim), expansion(size(L)) {
    Sparse g(size(L), size(L));
    highest(L, g, n);
    assert(size(L) - g.rank == m);
    int j = 0;
    vector<int64_t> b(m);
    for (int i = size(L) - 1; i >= 0; i--) {
      auto &v = expansion[i];
      auto &r = g.A[i];
      if (r.empty()) {
        v.resize(m);
        v[j++] = 1;
        continue;
      }
      fill(b.begin(), b.end(), 0);
      bool any = false;
      for (auto [k, z] : r)
        if (k != i && !expansion[k].empty()) {
          any = true;
          auto &u = expansion[k];
          for (int a = 0; a < m; a++)
            b[a] += (P - z) * u[a];
        }
      if (any) {
        v.resize(m);
        for (int a = 0; a < m; a++)
          v[a] = b[a] % P;
      }
    }
  }
  vector<int> project(const vector<int64_t> &r) {
    vector<int64_t> b(m);
    for (int k = 0; k < int(r.size()); k++) {
      int z = mod(r[k]);
      if (!z || expansion[k].empty())
        continue;
      auto &v = expansion[k];
      for (int a = 0; a < m; a++)
        b[a] += z * v[a];
    }
    vector<int> t(m);
    for (int a = 0; a < m; a++)
      t[a] = b[a] % P;
    return t;
  }
};
struct Dense {
  int m, rank = 0;
  vector<vector<int>> v;
  Dense(int m) : m(m), v(m) { assert(m <= 1000); }
  void add(vector<int> &r) {
    for (int i = 0; i < m; i++) {
      int z = r[i] % P;
      if (!z)
        continue;
      if (v[i].empty()) {
        rank++;
        v[i].resize(m);
        for (int j = i; j < m; j++)
          v[i][j] = (r[j] % P) * inv[z] % P;
        return;
      }
      for (int j = i; j < m; j++)
        r[j] += (P - z) * v[i][j];
    }
  }
};
using Poly = array<Row, 3>;
// Permute a certified pure bracket cycle. Apply off-diagonal
// matrix units and evaluate the alternating action at d=0,1,2.
struct TestRow {
  int f, n;
  T perm;
  vector<pair<int, int>> steps;
  Source *src;
  vector<Poly> tr;
  TestRow(T t, int f, vector<pair<int, int>> moves, int n)
      : f(f), n(n), steps(moves) {
    T s = t;
    sort(s.begin(), s.end());
    perm = {0, 1, 2, 3, 4};
    stable_sort(perm.begin(), perm.end(),
                [&](int a, int b) { return t[a] < t[b]; });
    src = &seeds[n].at(s);
    tr.resize(size(src->rows));
  }
  void evaluate(int id, List &L) {
    auto &v = tr[id];
    if (!v[0].empty())
      return;
    A a = src->rows.v[id];
    a[0] = f;
    for (int l = 1; l <= n; l++)
      a[l] = makeperm(perm, a[l]);
    Cycle z;
    addterm(z, a, 1, n);
    for (auto [i, j] : steps)
      actop(z, i, j, n);
    Row b;
    for (int d = 0; d < 3; d++) {
      auto &r = v[d];
      for (auto [x, h] : z) {
        b.clear();
        for (int l = 1; l <= n; l++)
          diff(L, b, omit(x, l), x[l], l % 2 ? 1 : -1, d, n - 1);
        for (auto [q, w] : b)
          r.emplace_back(q, mod(int64_t(h) * w));
      }
      assert(r.size() < 1000000);
      compact(r);
      for (auto &a : r)
        a.second %= P;
      r.shrink_to_fit();
    }
    if (v[0].empty())
      v[0].emplace_back(0, 0);
  }
  array<vector<int>, 3> projected(int u, List &L, Projection &M) {
    array<vector<int64_t>, 3> r;
    for (auto &t : r)
      t.resize(size(L));
    for (auto [i, z] : src->rel[u]) {
      evaluate(i, L);
      for (int d = 0; d < 3; d++)
        for (auto [j, g] : tr[i][d])
          r[d][j] += z * g;
    }
    return {M.project(r[0]), M.project(r[1]), M.project(r[2])};
  }
};
int test(W w, List &L, int n, int dim, int target) {
  int m = (pot ? -1 : 1) - 5 - accumulate(w.begin(), w.end(), 0);
  int lo = max({(pot ? 3 : 2) - (n == 4), 3 - m, (pot ? 17 : 13) - chi(w)}),
      hi = pot ? 9 : 11;
  if (hi < lo || !target)
    return 0;
  assert(target > 0 && target <= dim);
  L.start();
  Projection M(L, n, dim);
  vector<TestRow> ts;
  for (int f = 0; f < 4; f++) {
    auto a = w;
    a[f] += pot ? 1 : -1;
    for (auto &[t, u] : lifts(weight(a, n + 1), n == 4 ? 7 : 9)) {
      auto v = t;
      sort(v.begin(), v.end());
      auto j = seeds[n + 1].find(v);
      if (j != seeds[n + 1].end() && !j->second.rel.empty())
        ts.emplace_back(t, f, u, n + 1);
    }
  }
  vector<Dense> ranks(hi - lo + 1, Dense(dim));
  int rem = ranks.size();
  vector<int> r(dim);
  for (int i = 0; rem; i++) {
    bool more = false;
    for (auto &t : ts)
      if (i < int(t.src->rel.size())) {
        more = true;
        auto a = t.projected(i, L, M);
        for (int d = lo; d <= hi; d++) {
          auto &g = ranks[d - lo];
          if (g.rank == target)
            continue;
          for (int k = 0; k < dim; k++)
            r[k] = mod(((d - 1) * (d - 2) / 2) * a[0][k] -
                       (d * (d - 2)) * a[1][k] + (d * (d - 1) / 2) * a[2][k]);
          g.add(r);
          if (g.rank == target)
            rem--;
        }
        if (!rem)
          break;
      }
    if (!more)
      break;
  }
  if (rem) {
    cout << "failure " << pot << " n " << n << " w";
    for (int x : w)
      cout << " " << x;
    cout << " target " << target << " dimension " << dim << " d " << lo
         << " ranks";
    for (auto &g : ranks)
      cout << " " << g.rank;
    cout << endl;
  }
  assert(!rem);
  return int(ranks.size());
}

} // namespace five
