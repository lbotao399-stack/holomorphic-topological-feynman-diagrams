// Leading compatibility equations on three quadratic insertions.
#include "brackets.hpp"

int main() {
  init();
  blocks();
#ifdef FIFTH
  for (int d = 5; d <= 5; d++) {
#else
  for (int d = 6; d <= 12; d++) {
#endif
    int nh = 0, nb = 0, nj = 0, nin = 0, nout = 0, nblocks = 0, miss = 0;
    for (auto &[w, S] : weights) {
      if (S.h.empty() || accumulate(w.begin(), w.end(), 0) > d - 5)
        continue;
      indices(S);
      int n = S.b.size() + S.h.size();
      Sparse g(n, 256), in(S.u.size() + S.v.size(), 99999),
          j(S.t.size() + S.y.size(), 99999);
      Row r;
      int k = 0;
      for (auto &a : S.b) {
        jacobi(a, r);
        int old = j.rank;
        j.add(r);
        if (j.rank > old)
          g.add({{k, 1}});
        k++;
      }
      for (auto &a : S.h) {
        row<2>(a, d, r);
        int old = in.rank;
        in.add(r);
        if (in.rank > old)
          g.add({{k, 1}});
        k++;
      }
      int init = g.rank;
      for (auto &a : S.out) {
        row<3>(a, d, r);
        g.add(r);
      }
      int m = 0;
      if (g.rank < n) {
        Residual res;
        res.build(g);
        res.witness(g);
        for (auto &a : S.out) {
          row<3>(a, d, r);
          res.push(g, r);
          if (res.rank == res.m)
            break;
        }
        m = res.rank;
      }
      nblocks++;
      nh += S.h.size();
      nb += S.b.size();
      nj += j.rank;
      nin += in.rank;
      nout += g.rank + m - init;
      miss += n - g.rank - m;
      assert(g.rank + m == n);
    }
    cout << "d " << d << " blocks " << nblocks << " H " << nh << " B " << nb
         << " J " << nj << " incoming " << nin << " outgoing " << nout
         << " residual " << miss << endl;
  }
}
