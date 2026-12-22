#include "five.hpp"
namespace five {
// Project the remaining linear system onto at most 3200 free coordinates.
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
  int skip = int(free.size()) - 3200;
  for (int j = 0; j < skip; j++) {
    Row add{{free[j], 1}};
    for (int a = 0; a < 5; a++) {
      seed = 1664525u * seed + 1013904223u;
      int p = skip + ((seed >> 8) % 3200);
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
  for (int i = 0; i < 24; i++) {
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

bool take5(T t) { return charge(t) >= 6 || t == T{-3, -2, -1, 0, 1}; }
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
  for (int l : {2, 3, 4, 5}) {
    auto select = [l](T t) { return l < 5 || take5(t); };
    certify(l, l == 5 ? 5 : 0, select, [l](Source &s, T t) {
      if (l == 5 && charge(t) < 7 && s.a > 1800)
        s.rel = sample(s.rows, s.cols, l, s.k);
      else {
        s.rel = nullmod(s.rows, s.cols, l);
        assert(int(s.rel.size()) == s.k);
        if (l == 5 && s.rel.size() > 600)
          s.rel.resize(600);
      }
      for (auto &r : s.rel)
        r.shrink_to_fit();
    });
  }
}
vector<pair<T, vector<pair<int, int>>>> transfer(T t, int mincharge) {
  vector<pair<T, vector<pair<int, int>>>> u;
  auto a = t;
  sort(a.begin(), a.end());
  if (charge(a) >= mincharge) {
    u.emplace_back(t, vector<pair<int, int>>{});
    return u;
  }
  if (t[4] < t[1]) {
    int k = mincharge + t[0] + t[4];
    for (int r = 0; r <= k; r++)
      for (int g = r; g <= k; g++) {
        T z = t;
        z[4] -= k;
        z[1] += r;
        z[2] += g - r;
        z[3] += k - g;
        vector<pair<int, int>> ops;
        for (int i = 0; i < k; i++)
          ops.emplace_back(4, i < r ? 1 : i < g ? 2 : 3);
        u.emplace_back(z, ops);
      }
    return u;
  }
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
int check(W w, List &L, int n, int dim, int target) {
  int m = -3 - accumulate(w.begin(), w.end(), 0);
  int lo = max({(n == 4 ? 3 : 0) - m, n - 2, 7 + w[0]}), hi = 12;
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
  for (int cut = (n == 4 ? 7 : 0); cut >= (n == 4 ? 5 : 0) && rem; cut--) {
    vector<TestRow> ts;
    for (int f = 0; f < 4; f++) {
      auto a = w;
      a[f]--;
      for (auto &[t, u] : transfer(weight(a, n + 1), cut)) {
        auto v = t;
        sort(v.begin(), v.end());
        auto j = seeds[n + 1].find(v);
        if (j == seeds[n + 1].end() || j->second.rel.empty())
          continue;
        if (cut == 5 && charge(v) != 5)
          continue;
        if (cut == 6 && charge(v) != 6)
          continue;
        if (cut > 0 && cut < 7) {
          TestRow q(t, f, u, n + 1);
          for (int i = 0; rem && i < int(q.src->rel.size()) && i < 24; i++)
            add(q, i);
          if (!rem)
            break;
        } else
          ts.emplace_back(t, f, u, n + 1);
      }
      if (!rem)
        break;
    }
    for (int i = 0; rem && i < (n == 4 ? 150 : 5000); i++) {
      bool more = false;
      for (auto &t : ts)
        if (i < int(t.src->rel.size())) {
          more = true;
          add(t, i);
          if (!rem)
            break;
        }
      if (!more)
        break;
    }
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
using namespace five;
int main() {
  cout << "Prime " << P << endl;
  chains();
  prepare();
  labels(false);
  W w;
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
