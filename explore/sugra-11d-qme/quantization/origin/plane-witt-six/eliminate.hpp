#include "core.hpp"
#include <fstream>
#include <numeric>
using sp = vector<pair<int, int>>;
bool order(W const &x, W const &y) {
  if (x.t != y.t)
    return x.t < y.t;
  if (x.q != y.q)
    return x.q > y.q;
  if (x.f.r() != y.f.r())
    return x.f.r() < y.f.r();
  int a = accumulate(x.w.begin(), x.w.end(), 0),
      b = accumulate(y.w.begin(), y.w.end(), 0);
  if (a != b)
    return a > b;
  if (x.w != y.w)
    return x.w < y.w;
  if (x.r != y.r)
    return x.r < y.r;
  if (x.z != y.z)
    return x.z < y.z;
  return x.f < y.f;
}
struct Elim {
  vector<W> rows;
  map<W, int> idx;
  vector<sp> piv;
  long long nnz = 0;
  int rank = 0;
  Elim(bool mark = false, int deg = 11) {
    rows = harmonic(deg, mark ? 5 : 4, mark);
    sort(rows.begin(), rows.end(), order);
    for (auto x : rows) {
      int i = idx.size();
      idx.emplace(x, i);
    }
    piv.resize(rows.size());
  }
  Map get(Chain const &v) {
    Map row;
    for (auto &[a, c] : v)
      row[idx.at(a)] = c;
    return row;
  }
  int reduce(Map const &row) {
    int n = rows.size();
    vector<long long> z(n);
    for (auto [i, v] : row)
      z[i] = v;
    for (int j = 0; j < n; ++j) {
      int f = md(z[j] % p);
      if (!f)
        continue;
      auto &r = piv[j];
      if (r.empty()) {
        ++rank;
        int s = inv(f);
        for (int i = j; i < n; ++i)
          if (int a = md((z[i] % p) * s))
            r.emplace_back(i, a);
        nnz += r.size();
        return j;
      }
      for (auto [i, a] : r)
        z[i] -= f * a;
    }
    return -1;
  }
};
