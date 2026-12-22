#include "five.hpp"
namespace five {
void init3() {
  init();
  int n;
  T t;
  while (cin >> n && n) {
    for (auto &v : t)
      cin >> v;
    auto &s = seeds[n][t];
    cin >> s.a >> s.b >> s.c >> s.d >> s.k;
  }
  for (int l : {2, 3, 4}) {
    certify(
        l, 0, [](T) { return true; },
        [l](Source &s, T) {
          s.rel = nullmod(s.rows, s.cols, l);
          assert(int(s.rel.size()) == s.k);
        });
  }
  prepare();

  for (int f = 0; f < 4; f++)
    for (int i = 0; i < 70; i++) {
      A a{};
      a[0] = f;
      a[1] = i;
      auto w = unit(f) + Q.weight[i];
      if (first(w))
        bands[1][w].v.push_back(a);
      for (int j = i + 1; j < 70; j++) {
        A b = a;
        b[2] = j;
        auto u = w + Q.weight[j];
        if (first(u))
          bands[2][u].v.push_back(b);
        for (int k = j + 1; k < 70; k++) {
          auto c = b;
          c[3] = k;
          auto v = u + Q.weight[k];
          if (first(v))
            bands[3][v].v.push_back(c);
        }
      }
    }
}
int small(W w, List &L, int n, int dim, int target) {
  int m = -2 - accumulate(w.begin(), w.end(), 0);
  int lo = max(3 - m, 2), hi = 13;
  if (lo > hi || !target)
    return 0;
  L.start();
  Projection M(L, n, dim);
  vector<Dense> ranks(hi - lo + 1, Dense(dim));
  int rem = ranks.size();
  vector<TestRow> ts;
  for (int f = 0; f < 4; f++) {
    auto a = w;
    a[f]--;
    auto t = weight(a, n + 1), v = t;
    sort(v.begin(), v.end());
    if (seeds[n + 1].count(v))
      ts.emplace_back(t, f, vector<pair<int, int>>{}, n + 1);
  }
  vector<int> r(dim);
  for (int i = 0; rem; i++) {
    bool any = false;
    for (auto &t : ts)
      if (i < int(t.src->rel.size())) {
        any = true;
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
    if (!any)
      break;
  }
  if (rem) {
    cout << "failure " << n;
    for (int v : w)
      cout << " " << v;
    cout << " d " << lo << " target " << target << " ranks";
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
  init3();
  int count = 0, totals[4]{};
  W w;
  while (cin >> w[0]) {
    for (int i = 1; i < 4; i++)
      cin >> w[i];
    for (int j = 1; j <= 3; j++) {
      int m, z;
      cin >> m >> z;
      totals[j] += small(w, bands[j][w], j, m, z);
    }
    count++;
  }
  assert(count == 170 && totals[1] == 94 && totals[2] == 476 &&
         totals[3] == 1577);
  cout << "weights " << count << " ranks " << totals[1] << " " << totals[2]
       << " " << totals[3] << endl;
}
