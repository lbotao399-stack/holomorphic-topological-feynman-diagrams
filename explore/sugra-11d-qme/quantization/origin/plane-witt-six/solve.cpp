#include "action.hpp"
#include <stdexcept>
void active_test() {
  int total = 0;
  for (int m = 0; m <= 1; m++) {
    marked = m;
    for (int s = 4 + m; s <= 6; s++) {
      int u = 28 + s - m;
      for (int l = 0; l + 3 * s + s * (s - 1) / 2 <= 34 + m; l++) {
        auto const &k = ker(s, l);
        int n[3] = {};
        for (B x : k.hom)
          n[x.k()]++;
        assert(n[0] == (l == 0 ? u + 1 : l == 1 ? u : 0));
        assert(n[1] == (l >= 2 ? 3 : 0) && n[2] == 0);
        total++;
      }
    }
  }
  marked = 0;
  cout << "Active complexes checked " << total << endl;
}
// Expand the proposed chains, then verify both original boundaries.
Map witness(Chain const &h, Elim &full, int bound) {
  marked = 1;
  Chain lift, red;
  for (auto const &[x, v] : h) {
    assert(x.deg() == 11 && x.balance() == 35 && x.d() >= 0 && x.f.c >= 0 &&
           x.t >= 5);
    Chain a;
    sub(red, transfer(x, true, &a), v);
    sub(lift, a, v);
  }
  assert(red.empty());
  assert(boundary(lift, true).empty());
  Chain m = alt(lift);
  assert(!m.empty() && boundary(m, true).empty());
  Chain a = J(m);
  marked = 0;
  assert(boundary(a, false).empty());
  for (auto const &[v, c] : a)
    assert(v.t >= bound);
  return full.get(simplify(std::move(a), false));
}
int main() {
  active_test();
  Elim full, high;
  auto basis = harmonic(12, 4, false);
  sort(basis.begin(), basis.end(), order);
  reverse(basis.begin(), basis.end());
  for (auto const &x : basis) {
    auto row = full.get(transfer(x, false));
    if (x.t >= 5)
      high.reduce(row);
    full.reduce(row);
  }
  cout << "Ordered dimensions in degree 12 and 11 " << basis.size() << " "
       << full.rows.size() << endl;
  cout << "Boundary ranks for at least five and four tails " << high.rank << " "
       << full.rank << endl;
  assert(basis.size() == 20453 && full.rows.size() == 31967);
  assert(full.rank == 16024 && high.rank == 2147);
  int before = full.rank, base = high.rank;
  for (int c = 0; c < 12; ++c) {
    W x;
    x.t = 6;
    x.r = {0, 1, 2, 3, 4, 7, 0};
    x.f.c = c;
    auto v = witness({{x, 1}}, full, 5);
    high.reduce(v);
    full.reduce(v);
  }
  cout << "First twelve gains for at least five and four tails "
       << high.rank - base << " " << full.rank - before << endl;
  assert(high.rank - base == 12 && full.rank - before == 11);
  W x;
  x.t = 5;
  x.r = {0, 1, 2, 3, 12, 0, 0};
  x.f.i = 2;
  assert(full.reduce(witness({{x, 1}}, full, 4)) >= 0);
  cout << "Rank with the additional active source " << full.rank - before
       << endl;
  int n, j = 0;
  while (cin >> n) {
    assert(n > 0);
    Chain h;
    while (n--) {
      W row;
      row.q = 1;
      row.t = 5;
      int coeff;
      cin >> row.w[0] >> row.z;
      for (int i = 0; i < 5; ++i)
        cin >> row.r[i];
      cin >> row.f.b >> row.f.c >> coeff;
      assert(cin && row.w[0] >= 1 && row.z >= 0 && row.r[0] >= 0 && coeff > 0 &&
             coeff < p);
      assert(row.f.b >= 0 && row.f.b < 2);
      for (int i = 1; i < 5; ++i)
        assert(row.r[i] > row.r[i - 1]);
      add(h, row, coeff);
    }
    auto v = witness(h, full, 4);
    int k = full.reduce(v);
    assert(k >= 0);
    ++j;
    cout << "Test " << j << " reduced support " << v.size() << " pivot " << k
         << " gain " << full.rank - before << endl;
  }
  assert(j == 26 && cin.eof() && full.rank - before == 38);
  cout << "Upper bound after the marked equation " << 42 - (12 - 11) - 38
       << endl;
}
