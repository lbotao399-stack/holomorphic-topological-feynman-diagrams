// Ordered triple with the third quadratic kept in an ordinary slot.
#include "../seven-transport/rank.hpp"
using Q = array<int, 3>;
using Quad = array<Q, 4>;
struct Data {
  int f;
  array<Q, 3> q;
};
vector<Q> qb;
int qi[5][5][5], w[70], d, v;
int vars;
int tags[5][70][70][70];
int key(const Data &t, int &s) {
  if (t.f == 3)
    return 0;
  int h[3];
  for (int i = 0; i < 3; i++) {
    auto q = t.q[i];
    h[i] = qi[q[0]][q[1]][q[2]];
    if (h[i] < 0)
      return 0;
  }
  if (h[0] == h[1])
    return 0;
  if (h[0] > h[1]) {
    swap(h[0], h[1]);
    s = -s;
  }
  int k = tags[t.f][h[0]][h[1]][h[2]];
  assert(k);
  return k;
}
void init() {
  for (int i = 1; i < P; i++)
    inv[i] = i == 1 ? 1 : P - P / i * inv[P % i] % P;
  for (int h = 2; h >= -1; h--)
    for (int a = 0; a < 5; a++)
      for (int b = 0; b < 5; b++)
        for (int c = b; c < 5; c++) {
          if (a == b && a == c) {
            qi[a][b][c] = -1;
            continue;
          }
          if ((b == 4) + (c == 4) - (a == 4) != h)
            continue;
          w[qb.size()] = h;
          qi[a][b][c] = qi[a][c][b] = qb.size();
          qb.push_back({a, b, c});
        }
}
// v is the number of vertical spectator labels.
void reset() {
  vars = 0;
  for (int f = 0; f < 5; f++)
    if (f != 3)
      for (int a = 0; a < 70; a++)
        for (int b = a + 1; b < 70; b++)
          for (int c = 0; c < 70; c++) {
            bool ok = w[a] + w[b] + w[c] == 5 + v + (f == 4);
            tags[f][a][b][c] = ok ? ++vars : 0;
          }
}
template <class F> void act(const Data &t, int i, int j, int z, F emit) {
  if (i == j)
    emit(t, d * z);
  if (i == 4 && t.f == j) {
    auto h = t;
    h.f = i;
    emit(h, z);
  }
  for (int k = 0; k < 3; k++) {
    if (t.q[k][0] == j) {
      auto h = t;
      h.q[k][0] = i;
      emit(h, z);
    }
    for (int l = 1; l < 3; l++)
      if (t.q[k][l] == i) {
        auto h = t;
        h.q[k][l] = j;
        emit(h, -z);
      }
  }
}
void low(const Data &t, Q x, int z, Row &r) {
  int a = x[0], b = x[1], c = x[2];
  auto emit = [&](const Data &h, int u) {
    int k = key(h, u);
    if (k)
      r.emplace_back(k - 1, u);
  };
  if (a == 3) {
    act(t, 3, c, z, [&](auto &h, int u) { act(h, 3, b, u, emit); });
    if (a == b)
      act(t, 3, c, -z, emit);
  } else {
    auto h = t;
    h.f = a;
    if (t.f == b)
      act(h, 3, c, -z, emit);
    if (t.f == c)
      act(h, 3, b, -z, emit);
  }
}
template <class F> void expand(Quad q, int i, int z, F emit) {
  if (i == 4) {
    emit(q, z);
    return;
  }
  auto [a, b, c] = q[i];
  expand(q, i + 1, z * 2, emit);
  if (a == b) {
    q[i] = {c, c, c};
    expand(q, i + 1, -z, emit);
  }
  if (a == c) {
    q[i] = {b, b, b};
    expand(q, i + 1, -z, emit);
  }
}
struct Test {
  int ch;
  vector<pair<Quad, int>> r;
};
vector<Test> tests;
void setup() {
  int m, c;
  while (cin >> m >> c) {
    assert(m >= 1 && m <= 7 && c >= 5 && c <= 8);
    Test t;
    t.ch = c;
    t.r.resize(m);
    for (auto &[q, s] : t.r) {
      cin >> s;
      assert(abs(s) <= 96);
      for (auto &x : q) {
        int i;
        cin >> i;
        assert(cin && i >= 0 && i < 70);
        x = qb[i];
      }
    }
    tests.push_back(std::move(t));
  }
}
void test() {
  reset();
  assert(vars == (v ? 72 : 1080));
  Sparse g(vars, vars);
  // The two sets of entries distinguish the cubic-quadratic changes.
  if (!v)
    for (int f = 0; f < 3; f++)
      for (int u = 0; u < 4; u++)
        for (int k = 0; k < 4; k++) {
          int j = 0;
          while (j == u || j == k)
            j++;
          Data p = {f, {qb[j], qb[k], Q{u, j, 4}}};
          int z = 1;
          int b = key(p, z);
          g.add({{b - 1, 1}});
          swap(p.q[1], p.q[2]);
          b = key(p, z);
          g.add({{b - 1, 1}});
        }
  assert(g.rank == (v ? 0 : 96));
  cout << "v " << v << " d " << d << " vars " << vars << " in " << g.rank;
  Row r;
  if (!v)
    for (int i = 0; i < 3; i++)
      for (int f = 0; f < 3; f++)
        for (int a = 0; a < 4; a++)
          for (int b = a + 1; b < 4; b++)
            for (int c = 0; c < 4; c++) {
              Data p = {f, {qb[a], qb[b], qb[c]}};
              r.clear();
              act(p, 4, i, 1, [&](const Data &h, int z) {
                int k = key(h, z);
                if (k)
                  r.emplace_back(k - 1, z);
              });
              g.add(r);
            }
  assert(g.rank == (v ? 0 : 312));
  cout << " shear " << g.rank;
  int count = 0;
  for (auto &t : tests) {
    if (g.rank == g.n)
      break;
    for (int f = 0; f < 5; f++)
      if (f != 3 && t.ch == 5 + v + (f == 4)) {
        r.clear();
        for (auto &[q, z] : t.r)
          expand(q, 0, z, [&](Quad y, int s) {
            for (int i = 0; i < 3; i++) {
              Data p = {f, {y[(i + 1) % 3], y[(i + 2) % 3], y[3]}};
              low(p, y[i], s, r);
            }
          });
        g.add(r);
      }
    count++;
  }
  assert(vars == g.rank);
  cout << " residual " << vars - g.rank << " tests " << count << endl;
}
int main() {
  init();
  setup();
  for (v = 1; v >= 0; v--)
    for (d = 5; d <= 11; d++)
      test();
}
