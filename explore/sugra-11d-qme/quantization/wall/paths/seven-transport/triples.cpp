// Four-momentum test for three quadratic insertions with seven slots in total.
// For a closed current the fourth slot is its potential modulo the momentum.
#include "rank.hpp"
#ifndef CURRENT
#define CURRENT 0
#endif
static_assert(CURRENT == 0 || CURRENT == 1);
constexpr int nv = 4 - CURRENT;
using Q = array<int, 3>;
using Quad = array<Q, 4>;
struct Data {
  array<int, 4> f, d;
  array<Q, 3> q;
};
vector<Q> qb;
vector<Quad> quad;
int qid[5][5][5], pairid[5][5], sympair[10][10];
vector<array<int, 4>> pairs;

int key(Data t, int &s) {
  int id = 0;
  for (int i = 0; i < 4; i++) {
    if (t.f[i] == i)
      return -1;
    id = id * 4 + t.f[i] - (t.f[i] > i);
  }
  int a = pairid[t.d[0]][t.d[1]], b = pairid[t.d[2]][t.d[3]];
  if (!a || !b)
    return -1;
  if (a * b < 0)
    s = -s;
  id = id * 55 + sympair[abs(a) - 1][abs(b) - 1];
  int r[3];
  for (int i = 0; i < 3; i++) {
    auto x = t.q[i];
    int y = qid[x[0]][x[1]][x[2]];
    if (y < 0)
      return -1;
    int j = i;
    while (j > 0 && r[j - 1] > y) {
      r[j] = r[j - 1];
      s = -s;
      j--;
    }
    if (j > 0 && r[j - 1] == y)
      return -1;
    r[j] = y;
  }
  if (r[0] >= 4 || r[1] >= 4 || r[2] >= 20)
    return -1;
  return (id * 6 + (r[1] * (r[1] - 1)) / 2 + r[0]) * 20 + r[2];
}
vector<int> ids(256 * 55 * 6 * 20);
int vars = 0;
// Simultaneous permutations of the vector momenta and frame labels.
void orbit(Data t) {
  int s = 1, i = key(t, s);
  if (i < 0 || ids[i])
    return;
  assert(s == 1);
  array<int, 5> p = {0, 1, 2, 3, 4};
  vector<int> js;
  bool bad = false;
  int k = vars + 1;
  do {
    auto u = t;
    for (int j = 0; j < 4; j++) {
      u.f[p[j]] = p[t.f[j]];
      u.d[j] = p[t.d[j]];
    }
    for (auto &x : u.q)
      for (auto &a : x)
        a = p[a];
    s = 1;
    if constexpr (CURRENT) {
      for (int j = 0; j < nv; j++)
        for (int k = 0; k < j; k++)
          if (p[k] > p[j])
            s = -s;
    }
    i = key(u, s);
    assert(i >= 0);
    if (ids[i] && ids[i] != s * k)
      bad = true;
    ids[i] = s * k;
    js.push_back(i);
  } while (next_permutation(p.begin(), p.begin() + nv));
  if (bad)
    for (auto i : js)
      ids[i] = -1'000'000;
  else
    vars++;
}
int count(Data t) {
  int k = CURRENT;
  for (int i = 0; i < 4; i++)
    if (t.f[i] == 4)
      k += i < nv ? 1 : -1;
  for (auto v : t.d)
    k -= v == 4;
  return k;
}
vector<Data> tests[5];
// Sort quadratics by the fifth-coordinate weight, starting with the four
// squares.
void init() {
  for (int i = 1; i < P; i++)
    inv[i] = i == 1 ? 1 : P - P / i * inv[P % i] % P;
  for (int w = 2; w >= -1; w--)
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        for (int k = j; k < 5; k++) {
          if (i == j && i == k) {
            qid[i][j][k] = -1;
            continue;
          }
          if ((j == 4) + (k == 4) - (i == 4) != w)
            continue;
          qid[i][j][k] = qid[i][k][j] = qb.size();
          qb.push_back({i, j, k});
        }
  assert(qb.size() == 70);
  vector<pair<int, int>> l;
  for (int a = 0; a < 5; a++)
    for (int b = a + 1; b < 5; b++) {
      l.emplace_back(a, b);
      pairid[a][b] = l.size();
      pairid[b][a] = -int(l.size());
    }
  for (int i = 0; i < 10; i++)
    for (int j = i; j < 10; j++) {
      sympair[i][j] = sympair[j][i] = pairs.size();
      pairs.push_back({l[i].first, l[i].second, l[j].first, l[j].second});
    }
  for (int n = 0; n < 256; n++)
    for (auto d : pairs) {
      Data t;
      t.d = d;
      int r = n;
      for (int j = 0; j < 4; j++) {
        t.f[j] = r % 4;
        t.f[j] += t.f[j] >= j;
        r /= 4;
      }
      int a = count(t);
      if (a < -2 || a > 1)
        continue;
      tests[a + 2].push_back(t);
      if (a > -1)
        continue;
      for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
          for (int k = (a == -1 ? j + 1 : 4); k < (a == -1 ? 4 : 20); k++) {
            t.q = {qb[i], qb[j], qb[k]};
            orbit(t);
          }
    }
  assert(vars == (CURRENT ? 5496 : 3733));
  cout << "prime " << P << " coordinates " << vars << endl;
}
// Frame derivative on all labels, including those of the three fixed
// quadratics.
template <class F> void action(const Data &t, int i, int j, int w, F emit) {
  if (i == j)
    emit(t, (7 + CURRENT) * w);
  for (int k = 0; k < 4; k++) {
    if (k >= nv && t.f[k] == i) {
      auto h = t;
      h.f[k] = j;
      emit(h, -w);
    }
    if (k < nv && t.f[k] == j) {
      auto h = t;
      h.f[k] = i;
      emit(h, w);
    }
    if (t.d[k] == i) {
      auto h = t;
      h.d[k] = j;
      emit(h, -w);
    }
  }
  for (int k = 0; k < 3; k++) {
    if (t.q[k][0] == j) {
      auto h = t;
      h.q[k][0] = i;
      emit(h, w);
    }
    for (int l = 1; l <= 2; l++)
      if (t.q[k][l] == i) {
        auto h = t;
        h.q[k][l] = j;
        emit(h, -w);
      }
  }
}
template <class F> void low(const Data &t, Q q, int w, F emit) {
  int a = q[0], b = q[1], c = q[2];
  if (a < 4) {
    action(t, a, c, w, [&](auto &h, int z) { action(h, a, b, z, emit); });
    if (a == b)
      action(t, a, c, -w, emit);
  }
  if constexpr (CURRENT) {
    if (t.f[3] == a) {
      auto h = t;
      h.f[3] = b;
      action(h, 3, c, w, emit);
      h.f[3] = c;
      action(h, 3, b, w, emit);
    }
  }
  for (int r = 0; r < nv; r++) {
    auto h = t;
    h.f[r] = a;
    if (t.f[r] == b)
      action(h, r, c, -w, emit);
    if (t.f[r] == c)
      action(h, r, b, -w, emit);
  }
}
template <class F> void expand(Quad q, int s, int w, F emit) {
  if (s == 4) {
    emit(q, w);
    return;
  }
  auto [a, b, c] = q[s];
  expand(q, s + 1, 2 * w, emit);
  if (a == b) {
    q[s] = {c, c, c};
    expand(q, s + 1, -w, emit);
  }
  if (a == c) {
    q[s] = {b, b, b};
    expand(q, s + 1, -w, emit);
  }
}
// Alternating Lie action after expanding the four divergence-free fields.
void build(Data t, Quad q, int w, Row &r) {
  auto emit = [&](auto &h, int z) {
    int s = 1, k = key(h, s);
    if (k < 0)
      return;
    int v = ids[k];
    assert(v);
    if (v != -1000000)
      r.emplace_back(abs(v) - 1, (v > 0 ? s : -s) * z);
  };
  expand(q, 0, w, [&](auto x, int c) {
    for (int i = 0; i < 4; i++) {
      int p = 0;
      for (int j = 0; j < 4; j++)
        if (j != i)
          t.q[p++] = x[j];
      low(t, x[i], (i % 2 ? -1 : 1) * c, emit);
    }
  });
}
int main() {
  init();
  Sparse el(vars, 100);
  int n, ch;
  cin >> n;
  assert(n > 0);
  for (int t = 0; t < n; t++) {
    int m;
    cin >> m >> ch;
    vector<pair<Quad, int>> terms(m);
    for (auto &[q, s] : terms) {
      cin >> s;
      for (auto &x : q)
        for (auto &z : x) {
          cin >> z;
          assert(0 <= z && z < 5);
        }
      assert(abs(s) <= 32);
    }
    assert(ch >= 5 && ch <= 8);
    if (el.rank == vars)
      break;
    for (auto &v : tests[ch - 5]) {
      Row r;
      for (auto &[q, s] : terms)
        build(v, q, s, r);
      if (!r.empty())
        el.add(r);
    }
  }
  assert(el.rank == (CURRENT ? 4799 : 3181));
  cout << "relations " << n << " rank " << el.rank << " residual "
       << vars - el.rank << endl;
}
