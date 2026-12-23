#include "../coupled-nine/five.hpp"
namespace five {
// Project onto at most the residual rank plus 112 free coordinates.
// Extra coordinate rows account for no part of the asserted original rank.

vector<Row> sample(List &l, List &dst, int n, int k) {
  int N = size(l), M = size(dst);
  vector<Row> R(M);
  Row r;
  for (int i = 0; i < N; i++) {
    row(l.v[i], n, nullptr, dst, r, 0);
    for (auto [j, z] : r)
      R[j].emplace_back(i, z);
  }
  sort(R.begin(), R.end(),
       [](auto &a, auto &b) { return a.size() < b.size(); });
  Sparse g(N, 256);
  for (auto &r : R)
    g.add(r);
  int target = N - k - g.rank;
  assert(target >= 0);
  vector<int> free;
  for (int i = 0; i < N; i++)
    if (g.A[i].empty())
      free.push_back(i);
  unsigned seed = 171889;
  int used = target + 112;
  int skip = int(free.size()) - used;
  for (int j = 0; j < skip; j++) {
    Row add{{free[j], 1}};
    for (int a = 0; a < 5; a++) {
      seed = 1664525u * seed + 1013904223u;
      int p = skip + ((seed >> 8) % used);
      seed = 1664525u * seed + 1013904223u;
      add.emplace_back(free[p], 1 + seed % (P - 1));
    }
    g.add(add);
  }
  Residual m;
  m.build(g);
  m.witness(g);
  for (auto &r : R) {
    if (m.rank == target)
      break;
    m.push(g, r);
  }
  assert(m.rank == target);

  vector<Row> out;
  for (int i = 0; i < 56; i++) {
    m.witness(g);
    for (auto &r : R) {
      int64_t v = 0;
      for (auto [j, z] : r)
        v += z * m.values[j];
      assert(!mod(v));
    }
    Row c;
    for (int u = 0; u < N; u++)
      if (m.values[u])
        c.emplace_back(u, m.values[u]);
    out.push_back(std::move(c));
  }
  return out;
}

void chains() {
  init();
  int n;
  T t;
  while (cin >> n && n) {
    for (auto &x : t)
      cin >> x;
    auto &s = seeds[n][t];
    cin >> s.a >> s.b >> s.c >> s.d >> s.e >> s.k;
  }

  for (int l : {2, 3, 4}) {
    auto select = [](T t) { return true; };
    certify(l, 0, select, [l](Source &s, T t) {
      s.rel = nullmod(s.rows, s.cols, l);
      assert(int(s.rel.size()) == s.k);
    });
  }
  prep(5, A{}, W{}, 1, 5, 0, 0, 4);
  for (int i = 0; i < 160; i++) {
    A a{};
    a[1] = i;
    prep(5, a, C.weight[i], 2, 3, 0, 1, 4);
  }
  for (auto &[w, s] : seeds[5]) {
    s.cols.start();
    assert(size(s.rows) == s.a && size(s.cols) == s.b);
    if (s.a >= 1500)
      s.rel = sample(s.rows, s.cols, 5, s.k);
    if (s.a < 1500) {
      s.rel = nullmod(s.rows, s.cols, 5);
      assert(int(s.rel.size()) == s.k);
    }
    s.cols = List{};
  }
}

bool get(const T &t, int n, Source *&src, T &perm) {
  T v = t;
  sort(v.begin(), v.end());
  if (!seeds[n].count(v))
    return false;
  perm = {0, 1, 2, 3, 4};
  stable_sort(perm.begin(), perm.end(),
              [&](int i, int j) { return t[i] < t[j]; });
  src = &seeds[n].at(v);
  return true;
}
void impose(W w, int n, int d, int goal, Dense &R, List &L, Projection &M) {
  if (!goal)
    return;
  int k = d + w[0] + 1;
  for (int f = 0; f < 4; f++) {
    W a = w;
    a[f] += pot ? 1 : -1;
    T t = weight(a, n);
    t[0] -= k;
    t[4] += k;
    Source *S;
    T perm;
    if (!get(t, n, S, perm))
      continue;
    for (auto &r : S->rel) {
      Cycle z;
      for (auto [i, c] : r) {
        A b = S->rows.v[i];
        b[0] = f;
        for (int j = 1; j <= n; j++)
          b[j] = makeperm(perm, b[j]);
        addterm(z, b, c, n);
      }
      for (int j = 0; j < k; j++)
        actop(z, 0, 4, n);
      vector<int64_t> vec(size(L));
      for (auto [b, c] : z)
        vec[L.id.at(key(b))] += c;
      auto v = M.project(vec);
      R.add(v);
      if (R.rank == goal)
        return;
    }
  }
}
struct Data {
  int h[5]{};
  int r[5]{};
};
void check(W w, int lo, int n, int dim, int k, Data *table) {
  if (!k)
    return;
  List &L = bands[n][w];
  L.start();
  Projection M(L, n, dim);
  vector<Dense> R(10, Dense(dim));
  for (int d = lo; d <= 8 + pot; d++) {
    if (!table[d].h[4])
      continue;
    int goal = k - table[d].h[n];
    impose(w, n, d, goal, R[d], L, M);
    assert(R[d].rank == goal);
  }
  auto done = [&]() {
    for (int d = lo; d <= 8 + pot; d++) {
      if (!table[d].h[4])
        continue;
      int goal = k;
      if (n == 4)
        goal -= table[d].r[3];
      if (R[d].rank < goal)
        return false;
    }
    return true;
  };
  for (int f = 0; f < 4 && !done(); f++) {
    W a = w;
    a[f] += pot ? 1 : -1;
    auto t = weight(a, n + 1);
    T v = t;
    sort(v.begin(), v.end());
    if (!seeds[n + 1].count(v))
      continue;
    TestRow q(t, f, {}, n + 1);
    for (int i = 0; i < (int)q.src->rel.size() && !done(); i++) {
      auto A = q.projected(i, L, M);
      for (int d = lo; d <= 8 + pot; d++) {
        if (!table[d].h[4])
          continue;
        int goal = k;
        if (n == 4)
          goal -= table[d].r[3];
        if (R[d].rank == goal)
          continue;
        vector<int> u(dim);
        for (int j = 0; j < dim; j++)
          u[j] = mod((d - 1) * (d - 2) / 2 * A[0][j] - d * (d - 2) * A[1][j] +
                     d * (d - 1) / 2 * A[2][j]);
        R[d].add(u);
      }
    }
  }
  for (int d = lo; d <= 8 + pot; d++)
    if (table[d].h[4])
      table[d].r[n] = max(0, R[d].rank - k + table[d].h[n]);
}

void run() {
  int p, count;
  cin >> p >> count;
  pot = p;
  labels(false);
  int totals[7] = {};
  for (int row = 0; row < count; row++) {
    W w;
    for (int &x : w)
      cin >> x;
    Data dat[10];
    int lo, m[5], k[5];
    cin >> lo;
    for (int n = 3; n <= 4; n++)
      cin >> m[n] >> k[n];
    for (int d = lo; d <= 8 + pot; d++)
      for (int n = 3; n <= 4; n++)
        cin >> dat[d].h[n];
    assert(cin);
    for (int n = 3; n <= 4; n++)
      check(w, lo, n, m[n], k[n], dat);
    for (int d = lo; d <= 8 + pot; d++) {
      auto &u = dat[d];
      if (!u.h[4])
        continue;
      assert(u.r[4] + u.r[3] == u.h[4]);
      totals[0]++;
      for (int n = 3; n <= 4; n++) {
        totals[n - 2] += k[n];
        totals[n] += u.h[n];
        totals[n + 2] += u.r[n];
      }
    }
  }
  cout << (pot ? "Two-form" : "Four-form")
       << " weights, horizontal, polynomial, ranks";
  for (int x : totals)
    cout << " " << x;
  cout << endl;
}
} // namespace five
int main() {
  using namespace five;
  cout << "Prime " << P << endl;
  chains();
  prepare();
  run();
  run();
}
