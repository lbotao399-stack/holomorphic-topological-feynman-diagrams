#pragma once
#include "stage.hpp"
// Restrict primary excess to at least five in the two-secondary target.
// First bound the rank there from above using the incoming map.
void joint_extra(Stream &one) {
  constexpr int cut = 5;
  Stream incoming(7, 12), two(8, 12);
  erase_if(incoming.all, [](const auto &v) {
    return v.first.x.back() < cut || v.first.r != 2;
  });
  gen.seed(128409311);
  incoming.push({7, 13, "-", 0, 0, "", 2});
  assert(incoming.got == 1086);
  gen.seed(16051727);
  for (auto &[g, n] : incoming.all)
    if (g.h() == 8) {
      two.bases.emplace_back(g);
      two.bases.back().build(n);
    }
  one.K.merge();
  assert(one.K.first == 0 && one.K.rows() == 160 && one.got == 125453);
  auto &L = one.K.layers.front().L;
  map<Shape, int> base;
  Dims targets;
  int n = 0, m = 0;
  for (auto &b : two.bases)
    if (b.x.back() >= cut) {
      base[b] = n;
      n += b.cols.size();
    }
  for (auto &[g, d] : two.all)
    if (g.h() == 9 && g.r == 2 && g.x.back() >= cut) {
      targets[g] = d + 20;
      m += d + 20;
    }
  cerr << "size " << m << " x " << n << "+" << L.rows() << endl;
  Matrix M(m, n + L.rows());
  gen.seed(3728251);
  int at = 0;
  for (auto &[g, t] : targets) {
    auto action = plans(g);
    auto cross = secondaryPlans(g);
    for (auto &[b, v] : cross)
      assert(weight(b) >= cut + 1);
    for (int i = 0; i < t; i += TILE) {
      int len = min(TILE, t - i);
      vector<Waves> waves(len);
      for (auto &w : waves)
        w = sample(g);
      for (auto &b : two.bases)
        if (action.count(b)) {
          int o = base.at(b);
          Matrix D(b.cols.size(), len);
          diff(b, g, action.at(b), D, 0, 0, len, waves);
          for (int j = 0; j < len; j++)
            for (int l = 0; l < D.rows(); l++)
              M.a[at + i + j][o + l] = D.a[l][j];
        }
      Matrix E(L.rows(), len);
      for (auto &b : one.bases)
        if (cross.count(b)) {
          int o = one.start.at(b);
          Matrix D(b.cols.size(), len);
          diff(b, g, cross.at(b), D, 0, 0, len, waves);
          add_product(E, L, o, D, 0);
        }
      for (int j = 0; j < len; j++)
        for (int l = 0; l < L.rows(); l++)
          M.a[at + i + j][n + l] = E.a[l][j];
    }
    cerr << g << " " << t << " " << timer() << endl;
    at += t;
  }
  Matrix A(m, n);
  for (int i = 0; i < m; i++)
    copy_n(M.a[i].begin(), n, A.a[i].begin());
  int r = A.rank().size(), s = M.rank().size();
  assert(n == 3146 && m == at && r + incoming.got == n && s == r + 1);
  cout << "primary one, primary excess >= " << cut << " rows " << m
       << " columns " << n << " rank " << r << " augmented " << s << endl;
}
