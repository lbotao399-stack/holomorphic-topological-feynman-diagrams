// Signed orbits on the four independent rows.
#include "frame.hpp"
static_assert(K == 2 || K == 3);
struct Test {
  int g;
  vector<pair<Quads, int>> terms;
};
int main(int argc, char **argv) {
  assert(argc == 2);
  ofstream out(argv[1]);
  assert(out);
  cout << "prime " << P << " k " << K << " type " << TYPE << " potential "
       << pot;
  init();
  choose();
  bases();
  Table H(0), F(1), G(2);
  Sparse el(H.vars, 220);
  prep(H, F, G, el, &out);
  out.close();
  assert(out);

  int m, g;
  vector<Test> tests;
  while (cin >> m >> g) {
    assert(m >= 1 && m <= 24 && g >= K + 1 && g <= 2 * K + 2);
    Test r{g, vector<pair<Quads, int>>(m)};
    for (auto &[qs, z] : r.terms) {
      cin >> z;
      assert(abs(z) <= 100);
      for (auto &q : qs) {
        int i;
        cin >> i;
        assert(cin && i >= 0 && i < 70);
        q = qb[i];
      }
    }
    tests.push_back(r);
  }
  stable_sort(tests.begin(), tests.end(),
              [](auto &a, auto &b) { return a.terms.size() < b.terms.size(); });
  assert(!tests.empty());

  Residual res;
  for (int pass = 0; pass <= 1; pass++) {
    if (pass) {
      if (el.rank == el.n)
        break;
      assert(el.n - el.rank < 3400);
      res.build(el);
      res.witness(el);
      shear(H, [&](auto &r) { res.push(el, r); });
    }

    for (auto &x : tests) {
      if (pass ? res.rank == res.m : el.rank == el.n)
        break;
      for (auto &f : sub[x.g]) {
        Row r;
        for (auto &[qs, k] : x.terms) {
          Data t{};
          static_cast<Frame &>(t) = f;
          t.q = qs;
          build(H, t, k, r);
        }
        if (r.empty())
          continue;
        if (pass)
          res.push(el, r);
        else
          el.add(r);
      }
    }
  }
  assert(el.rank + res.rank == el.n);
  cout << " full rank " << el.n << endl;
}
