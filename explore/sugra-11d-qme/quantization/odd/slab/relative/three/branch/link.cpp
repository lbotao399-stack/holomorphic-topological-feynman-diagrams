#include "outgoing.hpp"
#include "cross.hpp"
void joint(Stream &zero, int cut) {
  zero.K.merge();
  assert(zero.K.rows() > 0);
  Dims dims1 = dims(zero.sector + 10);
  int nr = 0, nc = 0;
  map<Shape, int> offset;
  vector<Basis> bases;
  Dims tests;
  gen.seed(4829331);
  for (auto &[g, n] : dims1)
    if (g.x[g.n()] >= cut) {
      if (g.h() == 8) {
        offset[g] = nc;
        auto &b = bases.emplace_back(g);
        b.build(n);
        assert(int(b.cols.size()) == n);
        nc += n;
      } else if (g.h() == 9) {
        tests[g] = n + 24;
        nr += n + 24;
      }
    }
  auto &K = zero.K.layers.front().L;
  cerr << "projection " << cut << " " << nr << " x " << nc << "+" << K.rows()
       << " " << timer() << endl;
  Matrix M(nr, nc + K.rows());
  int cursor = 0;
  gen.seed(5913731);
  for (auto &[g, n] : tests) {
    auto a = plans(g);
    Cross cross;
    cross.enter(g, zero.bases, zero.start);
    for (int at = 0; at < n; at += TILE) {
      int len = min(n - at, TILE);
      vector<Waves> w(len);
      for (auto &v : w)
        v = sample(g);
      for (auto &b : bases)
        if (a.count(b)) {
          Matrix vals(b.cols.size(), len);
          diff(b, a.at(b), vals, w);
          int off = offset.at(b);
          for (int j = 0; j < vals.rows(); j++)
            for (int k = 0; k < len; k++)
              M.a[cursor + at + k][off + j] = vals.a[j][k];
        }
      auto C = cross.evaluate(g, w, K, zero.K.first);
      for (int j = 0; j < C.rows(); j++)
        for (int k = 0; k < len; k++)
          M.a[cursor + at + k][nc + j] = C.a[j][k];
    }
    cursor += n;
    cerr << "test " << g << " " << n << " " << timer() << endl;
  }
  assert(cursor == nr);
  Matrix A(nr, nc);
  for (int i = 0; i < nr; i++)
    copy_n(M.a[i].begin(), nc, A.a[i].begin());
  int ra = A.rank().size(), rm = M.rank().size();
  cout << "joint " << zero.sector << " cut " << cut << " rows " << nr
       << " columns " << nc << " diagonal " << ra << " augmented " << rm
       << " gain " << rm - ra << endl;
}
int main() {
  Stream zero(8, 200, 0, 460);
  zero.limitrow = 8600;
  zero.read("u200.log");
  zero.run();
  assert(zero.K.first == 0 && zero.K.rows() == 24);
  joint(zero, 5);
}
