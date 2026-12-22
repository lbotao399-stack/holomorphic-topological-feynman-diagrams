// Seven vectors, determinant five. Joint leading order of the first two rows.
#include "rank.hpp"

using Q = array<int, 3>;
using Quad = array<Q, 4>;
struct Data {
  array<int, 2> f, x;
  array<Q, 3> q;
};
vector<Q> qb;
int qid[5][5][5];
int det, power;
int key(const Data &t, int &s) {
  int id = 0;
  for (int i = 0; i < 2; i++) {
    if (t.f[i] == i)
      return -1;
    id = id * 4 + t.f[i] - (t.f[i] > i);
  }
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
  assert(t.x[0] + t.x[1] == power && t.x[0] >= 0 && t.x[1] >= 0);
  return ((id * 6 + (r[1] * (r[1] - 1)) / 2 + r[0]) * 20 + r[2]) * (power + 1) +
         t.x[0];
}
int ids[16 * 6 * 20 * 10];
struct Test {
  int charge;
  vector<pair<Quad, int>> terms;
};
vector<Test> rel;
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
  int n;
  cin >> n;
  assert(n == 1190);
  for (int t = 0; t < n; ++t) {
    int m, ch;
    cin >> m >> ch;
    assert(m <= 4 && ch >= 5 && ch <= 8);
    Test h{ch, vector<pair<Quad, int>>(m)};
    int level = 100;
    for (auto &[q, z] : h.terms) {
      cin >> z;
      assert(abs(z) <= 32);
      for (auto &x : q)
        for (auto &a : x) {
          cin >> a;
          assert(cin && a >= 0 && a < 5);
        }
      int deg = 0, vertical = 0;
      for (auto [a, b, c] : q) {
        deg += (a < 2) - (b < 2) - (c < 2);
        vertical += (b == 4) + (c == 4) - (a == 4);
      }
      assert(vertical == ch && (level == 100 || level == deg));
      level = deg;
    }
    rel.push_back(h);
  }
}
// Leading frame derivative. A matrix unit from outside to the active
// pair on a spectator label belongs to a previously removed weight.
template <class F> void action(const Data &t, int i, int j, int w, F emit) {
  if (i == j)
    emit(t, det * w);
  if (i < 2 && j < 2 && t.x[j]) {
    auto h = t;
    h.x[j]--;
    h.x[i]++;
    emit(h, w * t.x[j]);
  }
  for (int k = 0; k < 2; k++) {
    if (t.f[k] == j) {
      auto h = t;
      h.f[k] = i;
      emit(h, w);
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
  if (a < 2) {
    action(t, a, c, w, [&](auto &h, int z) { action(h, a, b, z, emit); });
    if (a == b)
      action(t, a, c, -w, emit);
  }
  for (int r = 0; r < 2; r++) {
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
void record(const Data &t, int z, Row &r) {
  int s = 1, k = key(t, s);
  if (k < 0)
    return;
  assert(ids[k] >= 0);
  r.emplace_back(ids[k], s * z);
}
void build(Data t, Quad q, int w, Row &r) {
  auto emit = [&](auto &h, int z) { record(h, z, r); };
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
int test(int v) {
  fill(begin(ids), end(ids), -1);
  int vars = 0;
  vector<Data> tests[4];
  for (int i = 1; i < 5; i++)
    for (int j = 0; j < 5; j++)
      if (j != 1)
        for (int a = 0; a <= power; a++) {
          Data t{{i, j}, {a, power - a}, {}};
          int n = v + (i == 4) + (j == 4);
          tests[n].push_back(t);
          if (n > 1)
            continue;
          for (int x = 0; x < 4; x++)
            for (int y = x + 1; y < 4; y++)
              for (int z = n ? y + 1 : 4; z < (n ? 4 : 20); z++) {
                t.q = {qb[x], qb[y], qb[z]};
                int s = 1, k = key(t, s);
                assert(s == 1 && k >= 0 && ids[k] == -1);
                ids[k] = vars++;
              }
        }
  assert(vars == (v ? 36 : 888) * (power + 1));
  Sparse el(vars, vars);
  if (!v) {
    // Fix the 144*(power+1) explicit cubic-quadratic boundaries.
    for (auto t : tests[0])
      for (int u = 0; u < 4; u++)
        for (int b = 0; b < 4; b++) {
          int a = 0;
          while (a == u || a == b)
            a++;
          t.q = {qb[a], qb[b], Q{u, a, 4}};
          Row r;
          record(t, 1, r);
          el.add(r);
        }
    assert(el.rank == 144 * (power + 1));
    // Invariance under completion shear on the two inactive rows.
    for (auto t : tests[0])
      for (int i : {2, 3})
        for (int x = 0; x < 4; x++) {
          for (int y = 0, j = 0; y < 4; y++)
            if (y != x)
              t.q[j++] = qb[y];
          Row r;
          action(t, 4, i, 1, [&](auto &h, int z) { record(h, z, r); });
          el.add(r);
        }
  }
  for (const auto &h : rel) {
    for (auto &t : tests[h.charge - 5]) {
      Row r;
      for (auto &[q, s] : h.terms)
        build(t, q, s, r);
      if (!r.empty())
        el.add(r);
    }
    if (el.rank == vars)
      break;
  }
  if (el.rank != vars)
    cerr << "partial " << det << " " << power << " " << v << " " << el.rank
         << " " << vars << endl;
  assert(el.rank == vars);
  return vars;
}
int main() {
  init();
  cout << "prime " << P << endl;
  int sum = 0;
  for (det = 5; det <= 13; det++) {
    int h = 0;
    for (power = 0; power <= 14 - det; power++) {
      h += test(1);
      h += test(0);
    }
    cout << "det " << det << " through degree " << 14 - det << " total " << h
         << endl;
    sum += h;
  }
  cout << "total " << sum << endl;
}
