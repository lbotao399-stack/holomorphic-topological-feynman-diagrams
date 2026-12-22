// Leading compatibility equations on two quadratic insertions.
#include "brackets.hpp"

int main() {
  init();
  blocks();
  for (int d = 1; d <= 13; d++) {
    int nh = 0, nb = 0, nj = 0, nin = 0, nout = 0, nblocks = 0, miss = 0;
    for (auto &[w, S] : weights) {
      if (S.u.empty() || accumulate(w.begin(), w.end(), 0) > d - 4)
        continue;
      indices(S);
      int n = S.v.size() + S.u.size();
      Sparse g(n, 256), in(920, 920), j(4 * 315, 4 * 315);
      Row r;
      int k = 0;
      for (auto &a : S.v) {
        r.clear();
        for (auto [h, value] : CQ[a[1]][a[2]])
          r.emplace_back(a[0] * 315 + h, value);
        int old = j.rank;
        j.add(r);
        if (j.rank > old)
          g.add({{k + int(S.u.size()), 1}});
        k++;
      }
      k = 0;
      for (auto &a : S.u) {
        row<1>(a, d, r);
        int old = in.rank;
        in.add(r);
        if (in.rank > old)
          g.add({{k, 1}});
        k++;
      }
      int init = g.rank;
      for (auto &a : S.h) {
        row<2>(a, d, r);
        g.add(r);
      }
      int m = 0;
      if (g.rank < n) {
        Residual res;
        res.build(g);
        res.witness(g);
        for (auto &a : S.h) {
          row<2>(a, d, r);
          res.push(g, r);
          if (res.rank == res.m)
            break;
        }
        m = res.rank;
      }
      nblocks++;
      nh += S.u.size();
      nb += S.v.size();
      nj += j.rank;
      nin += in.rank;
      nout += g.rank + m - init;
      miss += n - g.rank - m;
      assert(g.rank + m == n);
    }
    cout << "d " << d << " blocks " << nblocks << " G " << nh << " B " << nb
         << " J " << nj << " incoming " << nin << " outgoing " << nout
         << " residual " << miss << endl;
  }
}
