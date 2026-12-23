#include "../branch/core.hpp"
#include "../branch/product.hpp"
#include "free.hpp"

int main() {
  mt19937 source(8295);
  int trial = 0, mixed = 0;
  for (int t = 0; t < 50; t++) {
    const int n = 1 + source() % 230, x = source() % 55,
              pad = (n + 159) / 160 * 160;
    const int m = source() % 314, debt = source() % (n + 1);
    Matrix ordinary(m, n), joint(m, pad + x), saved(m, pad + x),
        plain(m, n + x);
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++)
        joint.a[i][j] = saved.a[i][j] = ordinary.a[i][j] = plain.a[i][j] =
            source() % P;
      for (int j = 0; j < x; j++)
        joint.a[i][pad + j] = saved.a[i][pad + j] = plain.a[i][n + j] =
            source() % P;
      if (t % 3 == 0 && i % 7 == 0)
        for (int j = 0; j < n; j++)
          joint.a[i][j] = saved.a[i][j] = ordinary.a[i][j] = plain.a[i][j] = 0;
    }
    Matrix K(0, 0), C(0, 0), recovered(0, 0);
    auto state = gen;
    auto a = ordinary.rank(&K, nullptr, debt, 16);
    auto expected = gen;
    gen = state;
    auto b = joint.rank(&C);
    // A zero retention budget returns the pivot indices in discovery order.
    if (!is_sorted(a.begin(), a.end()))
      assert(K.rows() == 0);
    sort(a.begin(), a.end());
    assert(b.size() >= a.size() && equal(a.begin(), a.end(), b.begin()));
    assert(b.size() == plain.rank().size());
    take_free_rows(C, recovered, n, a.size(), debt, 16);
    assert(expected == gen && recovered.rows() == K.rows());
    for (int i = 0; i < K.rows(); i++)
      assert(ranges::equal(K.a[i], recovered.a[i]));
    const int extra = int(b.size()) - int(a.size());
    const int free = x - extra;
    assert(free >= 0 && free <= C.rows());
    Matrix X(free, x);
    for (int i = 0; i < free; i++)
      for (int j = 0; j < x; j++)
        X.a[i][j] = C.a[C.rows() - free + i][pad + j];
    assert(int(X.rank().size()) == free);
    if (extra && free)
      mixed++;
    if (m && C.rows()) {
      Matrix transpose(pad + x, C.rows()), check(m, C.rows());
      for (int i = 0; i < C.rows(); i++)
        for (int j = 0; j < pad + x; j++)
          transpose.a[j][i] = C.a[i][j];
      add_product(check, saved, 0, transpose, 0);
      for (auto &row : check.a)
        for (int y : row)
          assert(!y);
    }
    trial++;
  }
  cout << "matched " << trial << " mixed " << mixed << endl;
}
