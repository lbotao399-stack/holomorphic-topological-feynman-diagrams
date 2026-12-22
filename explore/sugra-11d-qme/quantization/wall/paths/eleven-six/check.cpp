// Restriction of the frame compatibility equations to three momenta.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
#ifndef PRIME
#define PRIME 1009
#endif
constexpr int P = PRIME;
static_assert(P == 1009 || P == 1013);
#ifdef NDEBUG
#error Enable assertions
#endif
int mod(int64_t v) {
  v %= P;
  return v < 0 ? v + P : v;
}
int inv[P];
using Row = vector<pair<int, int>>;
struct Sparse {
  int n, rank, cap;
  vector<Row> A;
  vector<int> u;
  Sparse(int n, int cap) : n(n), rank(0), cap(cap), A(n), u(n) {}
  void compact(Row &r) {
    for (auto [j, v] : r)
      u[j] = mod(u[j] + v);
    int k = 0;
    for (auto [j, v] : r)
      if (u[j]) {
        r[k++] = {j, u[j]};
        u[j] = 0;
      }
    r.resize(k);
    sort(r.begin(), r.end());
  }
  void add(Row r) {
    compact(r);
    static Row buf;
    int steps = 0;
    while (!r.empty()) {
      if ((int)r.size() > cap || ++steps > 1000)
        return;
      auto &a = A[r[0].first];
      if (a.empty() || a.size() > r.size()) {
        rank += a.empty();
        int z = inv[r[0].second];
        for (auto &p : r)
          p.second = p.second * z % P;
        r.swap(a);
        if (r.empty())
          return;
      }
      int z = P - r[0].second;
      buf.clear();
      for (size_t i = 1, j = 1; i < r.size() || j < a.size();) {
        if (j == a.size() || (i < r.size() && r[i].first < a[j].first)) {
          buf.push_back(r[i++]);
          continue;
        }
        int k = a[j].first, c = z * a[j++].second;
        if (i < r.size() && r[i].first == k)
          c += r[i++].second;
        if (c % P)
          buf.push_back({k, c % P});
      }
      r.swap(buf);
    }
  }
};
using Q = array<int, 3>;
struct Label {
  array<int, 3> f, x, y;
  Q q;
};
vector<Q> quad[2];
int qid[4][3][3];
// A list of triples (first quadratic, second quadratic, multiplicity)
// with vanishing bracket sum. The external output has label three.
vector<vector<Q>> relations[2];
void init() {
  for (int i = 1; i < P; i++)
    inv[i] = i == 1 ? 1 : P - P / i * inv[P % i] % P;
  for (int a = 0; a < 4; a++)
    for (int b = 0; b < 3; b++)
      for (int c = b; c < 3; c++) {
        int e = a == 3;
        qid[a][b][c] = qid[a][c][b] = a == b && a == c ? -1 : quad[e].size();
        if (a != b || a != c)
          quad[e].push_back({a, b, c});
      }
  for (int e : {0, 1}) {
    int n;
    cin >> n;
    assert(n == 81 - e);
    for (int r = 0; r < n; r++) {
      int s;
      cin >> s;
      assert(s <= 3);
      vector<Q> k(s);
      for (auto &q : k)
        cin >> q[0] >> q[1] >> q[2];
      relations[e].push_back(k);
    }
  }
}
// det^N S_(A,B,0), R active vector polarizations in the triple.
int N, A, B, R;
template <class F> void action(const Label &t, int a, int b, int w, F emit) {
  if (a == b)
    emit(t, (N + B) * w);
  for (int i = 0; i < R; i++)
    if (t.f[i] == b) {
      auto h = t;
      h.f[i] = a;
      emit(h, w);
    }
  if (t.x[b]) {
    auto h = t;
    h.x[b]--;
    h.x[a]++;
    emit(h, w * t.x[b]);
  }
  if (t.y[a]) {
    auto h = t;
    h.y[a]--;
    h.y[b]++;
    emit(h, -w * t.y[a]);
  }
  if (t.q[0] == b) {
    auto h = t;
    h.q[0] = a;
    emit(h, w);
  }
  for (int i = 1; i < 3; i++)
    if (t.q[i] == a) {
      auto h = t;
      h.q[i] = b;
      emit(h, -w);
    }
}
template <class F> void low(const Label &t, Q q, int w, F emit) {
  int a = q[0], b = q[1], c = q[2];
  action(t, a, c, w, [&](auto &v, int k) { action(v, a, b, k, emit); });
  if (a == b)
    action(t, a, c, -w, emit);
  for (int i = 0; i < R; i++) {
    auto h = t;
    h.f[i] = a;
    if (t.f[i] == b)
      action(h, i, c, -w, emit);
    if (t.f[i] == c)
      action(h, i, b, -w, emit);
  }
}
template <class F> void act(const Label &t, Q q, int w, F emit) {
  int a = q[0], b = q[1], c = q[2];
  low(t, q, 2 * w, emit);
  if (a == b)
    low(t, {c, c, c}, -w, emit);
  if (a == c)
    low(t, {b, b, b}, -w, emit);
}
template <class F> void apply(Label t, Q x, Q y, int w, F emit) {
  auto [a, b, c] = y;
  t.q = y;
  act(t, x, 2 * w, emit);
  if (a == b) {
    t.q = {c, c, c};
    act(t, x, -w, emit);
  }
  if (a == c) {
    t.q = {b, b, b};
    act(t, x, -w, emit);
  }
}
// The last coordinate of x or y is determined by homogeneity.
int key(const Label &t) {
  int k = 0;
  for (int j = 0; j < R; j++) {
    if (t.f[j] == j)
      return -1;
    k = 2 * k + t.f[j] - (t.f[j] > j);
  }
  return ((k * 16 + t.x[0]) * 16 + t.x[1]) * 256 + 16 * t.y[0] + t.y[1];
}
int ids[8 * 65536];
vector<Label> basis;
vector<array<int, 3>> sym(int n) {
  vector<array<int, 3>> s;
  for (int j = 0; j <= n; j++)
    for (int k = 0; k <= n - j; k++)
      s.push_back({j, k, n - j - k});
  return s;
}
void makebasis() {
  basis.clear();
  for (int k = 0; k < (1 << R); k++)
    for (auto x : sym(A - B))
      for (auto y : sym(B)) {
        if (x[0] * y[0])
          continue;
        Label t = {{-1, -1, -1}, x, y, {-1, -1, -1}};
        for (int i = 0; i < R; i++) {
          int z = k >> i & 1;
          t.f[i] = z + (z >= i);
        }
        ids[key(t)] = basis.size();
        basis.push_back(t);
      }
  assert((int)basis.size() == (1 << R) * (A + 2) * (A - B + 1) * (B + 1) / 2);
}
// Straighten the trace ideal only after taking every derivative.
void record(Label t, int w, int q, int n, Row &r) {
  if (t.x[0] && t.y[0]) {
    t.x[0]--;
    t.y[0]--;
    for (int h = 1; h < 3; h++) {
      t.x[h]++;
      t.y[h]++;
      record(t, -w, q, n, r);
      t.x[h]--;
      t.y[h]--;
    }
    return;
  }
  int k = key(t);
  if (k >= 0)
    r.emplace_back(q * n + ids[k], w);
}
// Solve sparse pivots back to the remaining coordinates. Test original
// equations against the full substitution to finish each rank.
struct Residual {
  vector<vector<uint16_t>> pivots, expansion;
  vector<int32_t> col;
  int rank = 0, m;
  void build(const Sparse &a) {
    m = a.A.size() - a.rank;
    assert(m < 3400);
    pivots.resize(m);
    expansion.resize(a.A.size());
    col.resize(m);
    int j = 0;
    for (int i = int(a.A.size()) - 1; i >= 0; i--) {
      auto &v = expansion[i];
      if (a.A[i].empty()) {
        v.resize(m);
        v[j++] = 1;
        continue;
      }
      fill(col.begin(), col.end(), 0);
      bool nz = false;
      assert(a.A[i].size() <= 512);
      for (auto [x, k] : a.A[i])
        if (x != i) {
          assert(x > i);
          auto &w = expansion[x];
          if (w.empty())
            continue;
          nz = true;
          for (int u = 0; u < m; u++)
            col[u] += (P - k) * w[u];
        }
      if (nz &&
          any_of(col.begin(), col.end(), [](int t) { return t % P != 0; })) {
        v.resize(m);
        for (int u = 0; u < m; u++)
          v[u] = col[u] % P;
      }
    }
    assert(j == m);
  }
  void add(const Row &r) {
    if (m == rank)
      return;
    fill(col.begin(), col.end(), 0);
    int64_t h = 0;
    for (auto [i, n] : r)
      h += abs(n);
    assert(h < 1000000);
    for (auto [i, n] : r) {
      auto &v = expansion[i];
      if (v.empty())
        continue;
      for (int j = 0; j < m; j++)
        col[j] += n * v[j];
    }
    for (int j = 0; j < m; j++)
      col[j] = mod(col[j]);
    for (int i = 0; i < m; i++) {
      if (i == 1800)
        for (int j = i; j < m; j++)
          col[j] %= P;
      int z = col[i] % P;
      if (!z)
        continue;
      auto &v = pivots[i];
      if (v.empty()) {
        v.resize(m);
        rank++;
        for (int j = i; j < m; j++)
          v[j] = col[j] % P * inv[z] % P;
        return;
      }
      for (int j = i + 1; j < m; j++)
        col[j] += (P - z) * v[j];
    }
  }
};

void test(int ext) {
  int n = basis.size();
  int m = n * quad[ext].size();
  Sparse el(m, 48);
  // Gauge fix on a single diagonal quadratic.
  if (!ext)
    for (int k = 0; k < n; k++)
      el.add({{k + qid[0][0][1] * n, 1}});
  Row r;
  vector<Row> inc;
  vector<int64_t> total(n);
  // Incoming frame action on the potential for the internal test.
  if (!ext)
    for (auto x : quad[0])
      for (auto &t : basis) {
        r.clear();
        act(t, x, 1, [&](auto &v, int c) { record(v, c, 0, n, r); });
        inc.push_back(r);
      }
  Residual res;
  for (int pass = 0; pass < 3 && el.rank + res.rank < m; pass++) {
    el.cap = pass == 0 ? 30 : 100;
    if (pass == 2)
      res.build(el);
    for (auto &rel : relations[ext]) {
      if ((pass > 0 || ext) && el.rank + res.rank == m)
        break;
      for (auto &t : basis) {
        r.clear();
        auto emit = [&](auto &g, int w) {
          auto [a, b, c] = g.q;
          int j = qid[a][b][c];
          if (j >= 0)
            record(g, w, j, n, r);
        };
        for (auto [i, j, k] : rel) {
          auto x = quad[0][i], y = quad[ext][j];
          apply(t, x, y, k, emit);
          if (!ext)
            apply(t, y, x, -k, emit);
        }
        // Check every internal composition over the integers.
        if (!pass && !ext) {
          fill(total.begin(), total.end(), 0);
          for (auto [i, z] : r)
            for (auto [j, y] : inc[i])
              total[j] += int64_t(z) * y;
          for (auto z : total)
            assert(z == 0);
        }
        if (el.rank + res.rank < m) {
          if (pass == 2)
            res.add(r);
          else
            el.add(r);
        }
      }
    }
  }
  if (el.rank + res.rank < m) {
    cerr << "Incomplete rank " << N << " " << A << " " << B << " " << R << " "
         << ext << " " << m << " " << el.rank + res.rank << endl;
  }
  assert(el.rank + res.rank == m);
}
int main() {
  init();
  int blocks = 0, total = 0;
  cout << "prime " << P << endl;
  for (N = 4; N <= 10; N++) {
    int n = 0, d = 0;
    for (A = 0; A <= 12 - N; A++)
      for (B = 0; B <= A && B <= 11 - N; B++) {
        for (R = 0; R <= 3; R++) {
          makebasis();
          test(1);
          test(0);
          n++;
          d += basis.size();
        }
      }
    cout << "det " << N << " blocks " << n << " external " << 6 * d
         << " internal " << 15 * d << endl;
    blocks += n;
    total += d;
  }
  cout << "blocks " << blocks << " external " << 6 * total << " internal "
       << 15 * total << endl;
}
