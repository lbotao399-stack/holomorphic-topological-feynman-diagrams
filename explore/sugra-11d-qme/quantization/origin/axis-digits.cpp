// Candidate row combinations. The caller checks all integer identities.
#include "../quadratic/regular/pivot.hpp"
using LV = vector<int64_t>;
int main() {
  static_assert(P == 251 && sizeof(int) == 4);
  ios::sync_with_stdio(false);
  int n, m, h;
  cin >> n >> m >> h;
  check(n == 7416 && m == 10578 && h == 7);
  Mat A(m), B(m);
  for (int i = 0; i < m; i++) {
    int t;
    cin >> t;
    while (t--) {
      int r, v;
      cin >> r >> v;
      B[i].emplace_back(r, v);
      if (md(v))
        A[i].emplace_back(r, md(v));
    }
    combine(A[i]);
  }
  vector<LV> R(h, LV(n));
  for (auto &y : R) {
    int t;
    cin >> t;
    while (t--) {
      int j, v;
      cin >> j >> v;
      y[j] = v;
    }
  }
  check(cin.good());
  V used(n);
  Sparse ga(A, used);
  Solve hist;
  hist.links.resize(m);
  while (ga.choice() < 200000000)
    ga.step(used, &hist);
  check(ga.rank == 5073);
  V v(n), x(m), scale(m);
  for (auto &s : hist.history)
    for (auto [i, k] : s.col)
      if (s.i == i)
        scale[s.j] = inv(k);
  // Solve a digit and divide the exact error by the prime.
  for (int d = 0; d < 24; d++) {
    for (auto &rhs : R) {
      for (int i = 0; i < n; i++)
        v[i] = md(rhs[i]);
      fill(x.begin(), x.end(), 0);
      for (auto &s : hist.history)
        if (v[s.i]) {
          int z = md(v[s.i] * scale[s.j]);
          x[s.j] = z;
          for (auto [i, c] : s.col)
            v[i] = md(v[i] - z * c);
        }
      check(count(v.begin(), v.end(), 0) == n);
      for (auto it = hist.history.rbegin(); it != hist.history.rend(); ++it) {
        int j = it->j;
        for (auto [i, k] : hist.links[j])
          x[i] = md(x[i] + x[j] * k);
      }
      for (int j = 0; j < m; j++)
        if (x[j]) {
          for (auto [i, k] : B[j])
            rhs[i] -= int64_t(x[j]) * k;
        }
      for (auto &z : rhs) {
        check(z % P == 0);
        z /= P;
      }
      cout.write((const char *)x.data(), m * sizeof(int));
    }
  }
}
