#include "maps.hpp"
int pair5(const Vec &x, const Vec &y) {
  return md(inner_product(x.begin(), x.end(), y.begin(), 0));
}
#include "literal.hpp"
int main() {

  int checks = 0, nonzero = 0, alternate = 0;
  for (int h : {7, 8})
    for (int s : {0,   10,  11,  20,  21,  22,  30,  31,  100, 110, 111,
                  120, 121, 122, 130, 200, 210, 211, 220, 221, 222}) {
      Dims D = dims(s);
      int good = 0, off = 0;
      vector<Shape> targets;
      for (auto &[g, n] : D)
        if (g.h() == h + 1)
          targets.push_back(g);
      for (int i = int(targets.size()); i > 1; i--)
        swap(targets[i - 1], targets[gen() % i]);
      for (auto &g : targets) {
        auto plan = plans(g);
        for (auto &[src, n] : D)
          if (src.h() == h) {
            int cost = 1;
            Row q = src.x;
            sort(q.begin(), q.end());
            for (int k = 1; k < h; k++)
              if (q[k] == q[k - 1])
                cost *= count(q.begin(), q.end(), q[k]);
            if (cost > 500)
              continue;
            bool connected = false, cross = false;
            for (auto &[v, seq] : plan)
              if (possible(src, v)) {
                connected = true;
                cross |= v != src;
              }
            if (!connected || (!cross && good >= 3))
              continue;
            Basis b(src);
            for (int i = 0; i < 100 && b.cols.empty(); i++)
              b.generate();
            if (b.cols.empty())
              continue;
            Matrix eval(1, 2);
            vector<Waves> w{sample(g), sample(g)};
            bool mixed = false;
            for (auto &[v, seq] : plan)
              if (possible(src, v)) {
                if (v == src)
                  diff(b, seq, eval, w);
                else {
                  Basis copy(src);
                  if (reassign(b, v, copy)) {
                    mixed = true;
                    diff(copy, seq, eval, w);
                  }
                }
              }
            for (int i = 0; i < 2; i++) {
              int t = direct(b, g, w[i]);
              if (t != eval.a[0][i]) {
                cerr << "mismatch " << src << " -> " << g << " direct " << t
                     << " optimized " << int(eval.a[0][i]) << endl;
                return 1;
              }
              checks++;
              nonzero += !!t;
              alternate += mixed && t;
            }
            good++;
            off += mixed;
            if (good >= 5 || (off >= 2 && good >= 3))
              break;
          }
        if (good >= 5 || (off >= 2 && good >= 3) || (good >= 3 && !g.q && !g.p))
          break;
      }
      cout << "h " << h << " sector " << s << " trials " << good
           << " reassigned " << off << endl;
    }
  assert(checks && nonzero && alternate);
  cout << "direct " << checks << " nonzero " << nonzero
       << " reassigned nonzero " << alternate << endl;
}
