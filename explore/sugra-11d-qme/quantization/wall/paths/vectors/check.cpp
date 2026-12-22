// Deducing exactness of quadratic contractions for the six-vector test.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
#ifndef PRIME
#define PRIME 1009
#endif
constexpr int P = PRIME;
static_assert(P == 1009 || P == 1013);
using Row = vector<pair<int, int>>;

int inv[P];
int mod(int64_t x) {
  x %= P;
  return x < 0 ? x + P : x;
}
// A size or operation cutoff discards an equation. Every pivot retained is a
// rank lower bound.
struct Elim {
  vector<Row> A;
  int rank = 0;

  int cap = 72;
  void add(Row &r) {
    if (r.empty())
      return;

    sort(r.begin(), r.end());
    int len = 0;
    for (int i = 0; i < (int)r.size();) {
      int j = i;
      int64_t z = 0;
      while (j < (int)r.size() && r[j].first == r[i].first) {
        z += r[j].second;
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
        return;
      }
      int col = r.front().first;
      auto &a = A[col];
      if (a.empty() || a.size() > r.size()) {
        int f = inv[r.front().second];
        for (auto &p : r)
          p.second = p.second * f % P;
        rank += a.empty();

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
using Five = array<int, 5>;
using Q = array<int, 3>;
// f gives the five vector polarizations, d the two exterior pairs, q the
// inserted quadratic (or -1).
struct Data {
  Five f;
  array<int, 4> d;
  Q q;
};
int quad[5][5][5], tw[5][5], pairid[10][10];
vector<Q> qb;
struct Table {
  vector<int> ids;
  vector<Data> reps;
  int size() const { return reps.size(); }
  Table(int n) : ids(1024 * 55 * n) {}
  int key(Data t, int &sgn) const {
    int ix = 0;
    for (int k = 0; k < 5; k++) {
      if (t.f[k] == k)
        return -1;
      ix = ix * 4 + (t.f[k] - (t.f[k] > k));
    }
    int a = tw[t.d[0]][t.d[1]], b = tw[t.d[2]][t.d[3]];
    if (!a || !b)
      return -1;
    if (a * b < 0)
      sgn = -sgn;
    int z = pairid[abs(a) - 1][abs(b) - 1];
    int q = 0;
    if (t.q[0] >= 0) {
      q = quad[t.q[0]][t.q[1]][t.q[2]];
      if (q < 0)
        return -1;
    }
    return (ix * 55 + z) * (t.q[0] < 0 ? 1 : 70) + q;
  }
  int get(Data t) const {
    int s = 1, k = key(t, s);
    if (k < 0)
      return 0;
    int z = ids[k];
    return z == -999999 ? 0 : z * s;
  }
  void orbit(Data t) {
    int s = 1, j = key(t, s);
    if (j < 0 || ids[j])
      return;
    assert(s == 1);
    vector<int> a;
    bool bad = false;
    Five p = {0, 1, 2, 3, 4};
    int v = size() + 1;
    do {
      Data h = t;
      for (int i = 0; i < 5; i++)
        h.f[p[i]] = p[t.f[i]];
      for (auto &x : h.d)
        x = p[x];
      if (t.q[0] >= 0)
        for (auto &x : h.q)
          x = p[x];
      s = 1;
      j = key(h, s);
      assert(j >= 0);
      if (ids[j] && ids[j] != v * s)
        bad = true;
      ids[j] = v * s;
      a.push_back(j);
    } while (next_permutation(p.begin(), p.end()));
    if (bad) {
      for (int z : a)
        ids[z] = -999999;
    } else
      reps.push_back(t);
  }
};
Table before(1), after(70);
vector<Data> raw;
void tables() {
  vector<pair<int, int>> pairs;
  for (int i = 0; i < 5; i++)
    for (int j = i + 1; j < 5; j++) {
      pairs.emplace_back(i, j);
      tw[i][j] = pairs.size();
      tw[j][i] = -int(pairs.size());
    }
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++)
      for (int k = j; k < 5; k++) {
        if (i == j && j == k) {
          quad[i][j][k] = -1;
          continue;
        }
        quad[i][j][k] = quad[i][k][j] = qb.size();
        qb.push_back({i, j, k});
      }
  int u = 0;
  for (int i = 0; i < 10; i++)
    for (int j = i; j < 10; j++)
      pairid[i][j] = pairid[j][i] = u++;
  for (int k = 0; k < 1024; k++) {
    Five f;
    int z = k;
    for (int i = 0; i < 5; i++) {
      f[i] = z % 4;
      z /= 4;
      if (f[i] >= i)
        f[i]++;
    }
    for (int i = 0; i < 10; i++)
      for (int j = i; j < 10; j++) {
        Data t = {
            f,
            {pairs[i].first, pairs[i].second, pairs[j].first, pairs[j].second},
            {-1, -1, -1}};
        int sign = 1;
        if (!before.ids[before.key(t, sign)])
          raw.push_back(t);
        before.orbit(t);
        for (auto q : qb) {
          t.q = q;
          after.orbit(t);
        }
      }
  }
  assert(raw.size() == 505 && before.size() == 489 && after.size() == 33192);
  cout << "Frame test entries " << raw.size() << ", five-cochain coordinates "
       << before.size() << ", contractions " << after.size() << endl;
}
// Differentiate the determinant and the tensor indices at the identity frame.
template <typename Fn>
inline void act(const Data &t, int i, int b, int coeff, Fn emit) {
  if (i == b)
    emit(t, 7 * coeff);
  for (int k = 0; k < 5; k++)
    if (t.f[k] == b) {
      auto x = t;
      x.f[k] = i;
      emit(x, coeff);
    }
  for (int k = 0; k < 4; k++)
    if (t.d[k] == i) {
      auto x = t;
      x.d[k] = b;
      emit(x, -coeff);
    }
  if (t.q[0] == b) {
    auto x = t;
    x.q[0] = i;
    emit(x, coeff);
  }
  for (int k = 1; k < 3; k++)
    if (t.q[k] == i) {
      auto x = t;
      x.q[k] = b;
      emit(x, -coeff);
    }
}
// Insert z_b z_c times the a-th basis vector into the bracket.
template <typename Fn> inline void low(const Data &t, Q x, int coeff, Fn emit) {
  int a = x[0], b = x[1], c = x[2];
  act(t, a, c, coeff, [&](const Data &d, int k) { act(d, a, b, k, emit); });
  if (b == a)
    act(t, a, c, -coeff, emit);
  for (int i = 0; i < 5; i++) {
    Data d = t;
    d.f[i] = a;
    if (t.f[i] == b)
      act(d, i, c, -coeff, emit);
    if (t.f[i] == c)
      act(d, i, b, -coeff, emit);
  }
}
template <typename Fn>
inline void applyq(const Data &t, Q x, int coeff, Fn emit) {
  int a = x[0], b = x[1], c = x[2];
  low(t, x, coeff * 2, emit);
  if (a == b)
    low(t, {c, c, c}, -coeff, emit);
  if (a == c)
    low(t, {b, b, b}, -coeff, emit);
}
void record(Row &r, const Table &tab, const Data &t, int k) {
  int id = tab.get(t);
  if (id)
    r.emplace_back(abs(id) - 1, id > 0 ? k : -k);
}
// Express all coordinates in the remaining free variables by descending back
// substitution.
struct Residual {
  Elim reduced;
  vector<vector<int>> expansion;
  vector<int64_t> col;
  int m;
  void build(const Elim &a) {
    m = a.A.size() - a.rank;
    reduced.A.resize(m);
    reduced.cap = m + 1;
    expansion.resize(a.A.size());
    int j = 0;
    for (int i = int(a.A.size()) - 1; i >= 0; i--) {
      auto &v = expansion[i];
      v.resize(m);
      if (a.A[i].empty()) {
        v[j++] = 1;
        continue;
      }
      for (auto [x, k] : a.A[i])
        if (x != i) {
          assert(x > i);
          auto &w = expansion[x];
          for (int u = 0; u < m; u++)
            v[u] = (v[u] + (P - k) * w[u]) % P;
        }
    }
    col.resize(m);
    assert(j == m);
  }
  void add(const Row &r) {
    if (m == reduced.rank)
      return;
    fill(col.begin(), col.end(), 0);
    for (auto [i, n] : r) {
      auto &v = expansion[i];
      for (int j = 0; j < m; j++)
        col[j] += n * v[j];
    }
    Row w;
    for (int j = 0; j < m; j++)
      if (mod(col[j]))
        w.emplace_back(j, mod(col[j]));
    reduced.add(w);
  }
};

bool comm(Q x, Q y) {
  auto [a, b, c] = x;
  auto [i, j, k] = y;
  if (a == j || a == k || i == b || i == c)
    return false;
  if ((a == b || a == c) && (b == j || b == k || c == j || c == k))
    return false;
  if ((i == j || i == k) && (j == b || j == c || k == b || k == c))
    return false;
  return true;
}
void run() {
  for (int i = 1; i < P; i++)
    inv[i] = i == 1 ? 1 : P - (P / i) * inv[P % i] % P;
  Elim in;
  in.A.resize(before.size());
  in.cap = 2000;
  Row r;
  vector<Row> inc;
  el.A.resize(after.size());
  for (auto v : after.reps) {
    auto x = v.q;
    v.q = {-1, -1, -1};
    r.clear();
    applyq(v, x, 1, [&](auto &t, int h) { record(r, before, t, h); });
    inc.push_back(r);
    int old = in.rank;
    in.add(r);
    if (in.rank > old) {
      Row z = {{int(inc.size() - 1), 1}};
      el.add(z);
    }
  }
  assert(in.rank == before.size());
  cout << "Incoming rank " << in.rank << endl;

  Residual res;
  int pass = 0;
  auto test = [&](Data d, Q x, Q y) {
    r.clear();
    auto emit = [&](auto &t, int h) { record(r, after, t, h); };
    auto term = [&](Q x, Q y, int k) {
      d.q = y;
      applyq(d, x, 2 * k, emit);
      if (y[0] == y[1] || y[0] == y[2]) {
        auto r = y[0] == y[1] ? y[2] : y[1];
        d.q = {r, r, r};
        applyq(d, x, -k, emit);
      }
    };
    term(x, y, 1);
    term(y, x, -1);
    if (pass == 0) {
      vector<int64_t> total(before.size());
      for (auto [i, n] : r)
        for (auto [j, z] : inc[i])
          total[j] += n * z;
      for (auto z : total)
        assert(z == 0);
    }
    if (pass < 2)
      el.add(r);
    else
      res.add(r);
  };
  vector<pair<Q, Q>> pairs;
  for (auto x : qb)
    for (auto y : qb)
      if (x < y && comm(x, y))
        pairs.emplace_back(x, y);
  assert(pairs.size() == 825);
  cout << "Commuting pairs " << pairs.size() << ", equations "
       << pairs.size() * raw.size() << endl;
  for (; pass < 3; pass++) {
    if (pass == 2)
      res.build(el);
    el.cap = pass ? 256 : 48;
    for (auto d : raw) {
      if (pass == 2 && res.reduced.rank == res.m)
        break;
      for (auto [x, y] : pairs)
        test(d, x, y);
    }
    cout << "Pass " << pass + 1 << ", joint rank " << el.rank + res.reduced.rank
         << endl;
  }
  assert(res.reduced.rank == res.m);
  cout << "Compatibility rank " << after.size() - in.rank
       << ", remaining quotient 0" << endl;
}
int main() {
  cout << "Prime " << P << endl;
  tables();
  run();
}
