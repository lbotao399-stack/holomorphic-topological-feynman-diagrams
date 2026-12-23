#include "generic.hpp"
#include "literal.hpp"
int main() {
  int tests = 0, hits = 0;
  for (int p : {0, 1, 2}) {
    auto all = dims(10 * p);
    for (int h : {7, 8}) {
      int good = 0;
      for (auto &[s, dim] : all)
        if (s.h() == h) {
          auto moves = generic_perms(s);
          if (moves.size() > 120)
            continue;
          Basis b(s);
          for (int i = 0; i < 100 && b.cols.empty(); i++)
            b.generate();
          if (b.cols.empty())
            continue;
          b.cols.clear();
          b.tab.resize(2 * (1 << h) + 64);
          b.cols.push_back(generic_column(b, moves, b.desc[0]));
          int count = 0;
          for (auto &[g, n] : all)
            if (g.h() == h + 1) {
              auto a = full_plans(g.x);
              if (!a.count(b.whole()))
                continue;
              vector<Probe> probes;
              for (int j = 0; j < 2; j++) {
                Shape t = g;
                t.p = p + j;
                auto q = sample(t);
                probes.push_back({q, vectors(t, q)});
              }
              Matrix v(1, probes.size());
              eval_full(b, a.at(b.whole()), probes, v, 0);
              for (int j = 0; j < 2; j++) {
                Shape t = g;
                t.p = p + j;
                int directval = direct(b, t, probes[j].q);
                if (directval != v.a[0][j]) {
                  cerr << "mismatch " << b << " at " << t << " " << directval
                       << " vs " << int(v.a[0][j]) << endl;
                  return 1;
                }
                tests++;
                hits += !!directval;
              }
              if (++count >= 2)
                break;
            }
          if (count && ++good >= 10)
            break;
        }
    }
  }
  cout << "generic " << tests << " nonzero " << hits << endl;
}
