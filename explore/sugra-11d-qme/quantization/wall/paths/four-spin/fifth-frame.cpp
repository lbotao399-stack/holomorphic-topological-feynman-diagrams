#include "five.hpp"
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
  prep(5, A{}, W{}, 1, 5, 0, 0, 0);
  for (int i = 0; i < 160; i++) {
    A a{};
    a[1] = i;
    prep(5, a, C.weight[i], 2, 3, 0, 1, 0);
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
  }
}

// At equality of the first two dominant weights a genuine highest polynomial
// is killed also by the opposite shear, fixing e^5 and horizontal u.
void pole(W w, int dim) {
  int d = -w[0];
  List &L = bands[3][w];
  L.start();
  Projection M(L, 3, dim);
  for (int f = 0; f < 4; f++) {
    W a = w;
    a[f]--;
    auto t = weight(a, 4);
    t[0]--;
    t[4]++;
    T v = t;
    sort(v.begin(), v.end());
    if (!seeds[4].count(v))
      continue;
    TestRow q(t, f, {{0, 4}}, 4);
    for (int i = 0; i < int(q.src->rel.size()); i++) {
      auto b = q.projected(i, L, M);
      for (int j = 0; j < dim; j++)
        if (mod(((d - 1) * (d - 2) / 2) * b[0][j] - d * (d - 2) * b[1][j] +
                (d * (d - 1) / 2) * b[2][j]))
          return;
    }
  }
  assert(false);
}
int check(W w, List &L, int n, int dim, int target) {
  int m = -3 - accumulate(w.begin(), w.end(), 0);

  int lo = max({4 - m, 2, -w[0]}), hi = (w[0] > -2 ? 9 : 6 + w[0]);
  if (hi < lo || !target)
    return 0;
  assert(target > 0 && target <= dim);
  L.start();
  Projection M(L, n, dim);
  vector<Dense> ranks(hi - lo + 1, Dense(dim));
  int rem = ranks.size();
  vector<int> r(dim);
  auto add = [&](TestRow &t, int i) {
    auto a = t.projected(i, L, M);
    for (int d = lo; d <= hi; d++) {
      auto &g = ranks[d - lo];
      if (g.rank == target)
        continue;
      for (int k = 0; k < dim; k++)
        r[k] = mod(((d - 1) * (d - 2) / 2) * a[0][k] - (d * (d - 2)) * a[1][k] +
                   (d * (d - 1) / 2) * a[2][k]);
      g.add(r);
      if (g.rank == target)
        rem--;
    }
  };

  for (int f = 0; f < 4 && rem; f++) {
    W a = w;
    a[f]--;
    auto t = weight(a, n + 1);
    T v = t;
    sort(v.begin(), v.end());
    if (!seeds[n + 1].count(v))
      continue;
    TestRow q(t, f, {}, n + 1);
    for (int i = 0; rem && i < int(q.src->rel.size()); i++)
      add(q, i);
  }

  if (rem)
    for (int d = lo; d <= hi; d++)
      if (ranks[d - lo].rank < target) {
        assert(n == 4 && ((w == W{-2, -1, -1, -1} && d == 2) ||
                          (w == W{-1, 1, 1, 1} && d == 9)));
        cout << "Direct bracket case " << d;
        for (int x : w)
          cout << " " << -x;
        cout << endl;
      }
  return int(ranks.size());
}

} // namespace five
using namespace five;
int main() {
  cout << "Prime " << P << endl;
  chains();
  prepare();
  labels(false);
  W w;

  int np;
  cin >> np;
  for (int l = 0; l < np; l++) {
    int m;
    for (int &x : w)
      cin >> x;
    cin >> m;
    pole(w, m);
  }
  cout << "Opposite shear tests " << np << endl;
  int count = 0;
  int totals[5]{};
  while (cin >> w[0]) {
    for (int i = 1; i < 4; i++)
      cin >> w[i];
    for (int j = 1; j <= 4; j++) {
      int m, z;
      cin >> m >> z;
      totals[j] += check(w, bands[j][w], j, m, z);
    }
    count++;
  }
  cout << "Highest weights " << count << " action ranks";
  for (int j = 1; j <= 4; j++)
    cout << " " << totals[j];
  cout << endl;
}
