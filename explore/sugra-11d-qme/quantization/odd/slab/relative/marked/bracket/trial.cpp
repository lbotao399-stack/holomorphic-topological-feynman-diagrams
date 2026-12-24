#include "stream.hpp"

#include "literal.hpp"
int main() {
  int tests = 0, hits = 0, mix = 0;
  for (int sec : {0, 10, 20, 11, 30})
    for (int tgt : {10, 20, 11, 30, 21})
      for (int h : {MID - 1, MID}) {
        if (sec / 10 + sec % 10 > tgt / 10 + tgt % 10 || sec % 10 > tgt % 10)
          continue;
        Dims all = dims(sec), out = dims(tgt);
        int passed = 0;
        vector<Basis> bases;
        map<Shape, int> start;
        for (auto &[s, n] : all)
          if (s.h() == h) {
            int u = 1, m = 1;
            auto a = s.whole();
            for (int i = 1; i < h; i++) {
              u = a[i - 1] == a[i] ? u + 1 : 1;
              m *= u;
            }
            if (m > 800)
              continue;
            Basis b(s);
            for (int i = 0; i < 100 && b.cols.empty(); i++)
              b.generate();
            if (b.cols.empty())
              continue;
            start[s] = bases.size();
            bases.push_back(std::move(b));
          }
        int n = bases.size();
        Matrix I(n, n);
        for (int i = 0; i < n; i++)
          I.a[i][i] = 1;
        for (auto &[g, d] : out)
          if (g.h() == h + 1) {
            Cross c;
            c.enter(g, bases, start);
            if (c.jobs.empty())
              continue;
            vector<Waves> w{sample(g), sample(g)};
            auto M = c.evaluate(g, w, I);
            set<int> ids;
            for (auto &job : c.jobs)
              ids.insert(job.offset);
            for (int i : ids)
              for (int j = 0; j < 2; j++) {
                int v = direct(bases[i], g, w[j]);
                if (v != M.a[i][j]) {
                  cerr << "mismatch " << bases[i] << " -> " << g << " " << v
                       << " vs " << int(M.a[i][j]) << endl;
                  return 1;
                }
                tests++;
                hits += !!v;
                mix += v && sec == 10;
              }
            if (++passed >= 9)
              break;
          }
        cerr << sec << " to " << tgt << " h " << h << " checks " << tests
             << " hits " << hits << " " << timer() << endl;
      }
  cout << "crossed " << tests << " nonzero " << hits << " one to two nonzero "
       << mix << endl;
}
