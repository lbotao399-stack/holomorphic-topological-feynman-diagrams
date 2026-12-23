#include "stage.hpp"
int main() {
  low = 1;
  high = 9;
  for (int r : {1, 2}) {
    auto a = dims(5, r);
    for (auto [g, n] : a)
      if (g.h() == 9 && g.flag >= 0) {
        auto p = plans(g);
        for (auto &[s, z] : p) {
          if (group(s) != group(g))
            continue;
          Shape t = s;
          t.flag = g.flag;
          if (!a.count(t))
            continue;
          Basis b(t);
          int m = min(a[t], 25), a0 = 0;
          while ((int)b.cols.size() < m && a0++ < m * 8)
            b.generate();
          vector<Waves> w(55);
          for (auto &v : w)
            v = sample(g);
          for (int l = 0; l <= t.flag; l++) {
            Shape target = g;
            target.flag = l;
            Matrix out(b.cols.size(), w.size());
            for (int k = 1; k >= (r == 2 && l == 1 ? -1 : 1); k -= 2) {
              auto q = w;
              for (auto &v : q)
                v = shifted(target, v, k);
              auto plan = z;
              if (r == 2 && l == 1)
                for (auto &y : plan)
                  y.s = md(y.s * k * inv(2));
              diff(b, target, plan, out, 0, 0, w.size(), q);
            }
            if (l < t.flag) {
              for (auto v : out.store)
                assert(v == 0);
            }
            if (l == 1 && t.flag == 1 && r == 2) {
              Matrix direct(b.cols.size(), w.size());
              diff(b, g, z, direct, 0, 0, w.size(), w, true);
              assert(direct.store == out.store);
            }
          }
        }
      }
  }
}
