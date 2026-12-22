// Leading compatibility equations on three quadratic insertions.
#include "../eight-transport/brackets.hpp"

void triples() {
  for (int d = 3; d <= 8; d++) {
    int nh = 0, nb = 0, nj = 0, nin = 0, nout = 0, nblocks = 0, miss = 0;
    for (auto &[w, S] : weights) {
      if (S.h.empty() || accumulate(w.begin(), w.end(), 0) > d - 3)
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
    cout << "one-row 3 d " << d << " blocks " << nblocks << " H " << nh << " B "
         << nb << " J " << nj << " incoming " << nin << " outgoing " << nout
         << " residual " << miss << endl;
  }
}

void doubles() {
  for (int d = 3; d <= 8; d++) {
    int nh = 0, nb = 0, nj = 0, nin = 0, nout = 0, nblocks = 0, miss = 0;
    for (auto &[w, S] : weights) {
      if (S.u.empty() || accumulate(w.begin(), w.end(), 0) > d - 2)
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
    cout << "one-row 2 d " << d << " blocks " << nblocks << " G " << nh << " B "
         << nb << " J " << nj << " incoming " << nin << " outgoing " << nout
         << " residual " << miss << endl;
  }
}

int main() {
  init();
  blocks();
  doubles();
  triples();
}
