// Reflection-odd gauge coefficient at determinant order eight.
// The frame differentiation and sparse elimination use the vectors/check.cpp
// test.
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
// f gives the five vector polarizations, d the three alternating bivectors, q
// the inserted quadratic (or -1).
struct Data {
  Five f;
  array<int, 6> d;
  Q q;
};
int quad[5][5][5], tw[5][5], pairid[10][10][10];
vector<Q> qb;
struct Table {
  vector<int> ids;
  vector<Data> reps;
  int size() const { return reps.size(); }
  Table(int n) : ids(1024 * 120 * n) {}
  int key(Data t, int &sgn) const {
    int ix = 0;
    for (int k = 0; k < 5; k++) {
      if (t.f[k] == k)
        return -1;
      ix = ix * 4 + (t.f[k] - (t.f[k] > k));
    }

    int w[3];
    for (int j = 0; j < 3; j++) {
      w[j] = tw[t.d[2 * j]][t.d[2 * j + 1]];
      if (!w[j])
        return -1;
      if (w[j] < 0) {
        sgn = -sgn;
        w[j] = -w[j];
      }
      w[j]--;
      for (int k = j; k > 0; --k) {
        if (w[k - 1] == w[k])
          return -1;
        if (w[k - 1] < w[k])
          break;
        swap(w[k - 1], w[k]);
        sgn = -sgn;
      }
    }
    int z = pairid[w[0]][w[1]][w[2]];
    int q = 0;
    if (t.q[0] >= 0) {
      q = quad[t.q[0]][t.q[1]][t.q[2]];
      if (q < 0)
        return -1;
    }
    return (ix * 120 + z) * (t.q[0] < 0 ? 1 : 70) + q;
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
      for (int i = 0; i < 5; i++)
        for (int z = 0; z < i; z++)
          if (p[z] > p[i])
            s = -s;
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
    for (int j = i + 1; j < 10; j++)
      for (int l = j + 1; l < 10; l++)
        pairid[i][j][l] = u++;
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
      for (int j = i + 1; j < 10; j++)
        for (int l = j + 1; l < 10; l++) {
          Data t = {f,
                    {pairs[i].first, pairs[i].second, pairs[j].first,
                     pairs[j].second, pairs[l].first, pairs[l].second},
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

  assert(raw.size() == 1069 && before.size() == 1047 && after.size() == 72072);
  cout << "Frame test entries " << raw.size() << ", five-cochain coordinates "
       << before.size() << ", contractions " << after.size() << endl;
}
// Differentiate the determinant and the tensor indices at the identity frame.
template <typename Fn>
inline void act(const Data &t, int i, int b, int coeff, Fn emit) {
  if (i == b)
    emit(t, 4 * coeff);
  for (int k = 0; k < 5; k++)
    if (t.f[k] == b) {
      auto x = t;
      x.f[k] = i;
      emit(x, coeff);
    }
  for (int k = 0; k < 6; k++)
    if (t.d[k] == b) {
      auto x = t;
      x.d[k] = i;
      emit(x, coeff);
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
// Form fixed linear combinations of the original equations modulo P, then
// eliminate known pivots and rank the remaining columns by transposed
// elimination.

struct Residual {
  int m = 0, rank = 0, h = 0;
  uint32_t state = 791;
  vector<vector<uint16_t>> data;
  uint32_t rand0() {
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
  }
  void build(const Elim &a) {
    m = a.A.size() - a.rank;
    h = m + 80;
    assert(h * uint64_t(P - 1) * (P - 1) + P < (1ULL << 32));
    data.resize(a.A.size(), vector<uint16_t>(h));
  }
  void add(const Row &r) {
    int pick = rand0() % h;
    int coeff = (rand0() % (P - 1)) + 1;
    for (auto [i, n] : r)
      data[i][pick] = (data[i][pick] + coeff * mod(n)) % P;
  }
  void finish(const Elim &a) {
    vector<vector<uint16_t>> piv(h);
    vector<uint32_t> row(h);
    for (int i = 0; i < int(a.A.size()); i++) {
      if (!a.A[i].empty()) {
        for (auto [z, k] : a.A[i])
          if (z != i) {
            assert(z > i);
            auto &w = data[z];
            auto &v = data[i];
            for (int j = 0; j < h; j++)
              w[j] = (w[j] + (P - k) * v[j]) % P;
          }
      } else {
        copy(data[i].begin(), data[i].end(), row.begin());
        for (int c = 0; c < h; c++)
          if (auto z = row[c] % P) {
            auto &v = piv[c];
            if (v.empty()) {
              ++rank;
              v.resize(h);
              for (int j = c; j < h; j++)
                v[j] = row[j] % P * inv[z] % P;
              break;
            }
            for (int j = c + 1; j < h; j++)
              row[j] += (P - z) * v[j];
          }
      }
    }
  }
};
using Triple = array<int, 3>;
vector<vector<Triple>> pairs;
void read_pairs() {
  int n;
  while (cin >> n) {
    assert(n >= 1 && n <= 5);
    vector<Triple> v(n);
    for (auto &t : v) {
      cin >> t[0] >> t[1] >> t[2];
      assert(cin && t[0] >= 0 && t[0] < t[1] && t[1] < 70 && abs(t[2]) <= 6);
    }
    pairs.push_back(v);
  }
  assert(pairs.size() == 2105);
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
  auto test = [&](Data d, const vector<Triple> &ext) {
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
    for (auto [ix, iy, coeff] : ext) {
      term(qb[ix], qb[iy], coeff);
      term(qb[iy], qb[ix], -coeff);
    }
    if (pass == 1) {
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
  cout << "Quadratic tests " << pairs.size() << ", equations "
       << pairs.size() * raw.size() << endl;
  for (; pass < 3; pass++) {
    if (pass == 2)
      assert(int(el.A.size()) - el.rank <= 3500);
    if (pass == 2)
      res.build(el);
    el.cap = pass ? 180 : 50;
    for (auto d : raw) {
      if (pass == 2 && res.rank == res.m)
        break;
      for (auto &ext : pairs) {
        if (pass == 0 && ext.size() > 2)
          break;
        test(d, ext);
      }
    }
    if (pass == 2)
      res.finish(el);
    cout << "Pass " << pass + 1 << ", joint rank " << el.rank + res.rank
         << endl;
  }
  assert(el.rank + res.rank == after.size());
  cout << "Compatibility rank " << after.size() - in.rank
       << ", remaining quotient 0" << endl;
}
int main() {
  cout << "Prime " << P << endl;
  read_pairs();
  tables();
  run();
}
