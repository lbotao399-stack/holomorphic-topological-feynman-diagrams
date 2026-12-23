#include "outgoing.hpp"
#include "cross.hpp"
#include "literal.hpp"
int main() {
  int checks = 0, hits = 0;
  for (int r : {2}) {
    auto src = dims(100 * r), tgt = dims(100 * r + 10);
    for (auto &[g, n] : tgt)
      if (g.h() == 9 && g.x[g.n()] >= 2) {
        auto h = g;
        h.p = 0;
        auto a = plans(h);
        vector<Basis> basis;
        map<Shape, int> start;
        for (auto &[s, v] : src)
          if (s.h() == 8 && a.count(s)) {
            int run = 1, prod = 1;
            for (int i = 1; i < s.h(); i++) {
              run = s.x[i] == s.x[i - 1] ? run + 1 : 1;
              prod *= run;
            }
            if (prod > 48)
              continue;
            Basis b(s);
            for (int i = 0; i < 100 && b.cols.empty(); i++)
              b.generate();
            if (b.cols.empty())
              continue;
            start[s] = basis.size();
            basis.push_back(std::move(b));
          }
        if (basis.empty())
          continue;
        Matrix I(basis.size(), basis.size());
        for (int i = 0; i < I.n; i++)
          I.a[i][i] = 1;
        Cross cross;
        cross.enter(g, basis, start);
        vector<Waves> w{sample(g), sample(g)};
        auto val = cross.evaluate(g, w, I);
        for (int i = 0; i < I.n; i++)
          for (int j = 0; j < 2; j++) {
            int v = direct(basis[i], g, w[j]);
            if (v != val.a[i][j]) {
              cerr << basis[i] << " -> " << g << " " << v << " vs "
                   << int(val.a[i][j]) << endl;
              return 1;
            }
            checks++;
            hits += !!v;
          }
      }
  }
  cout << "crossed " << checks << " nonzero " << hits << endl;
}
