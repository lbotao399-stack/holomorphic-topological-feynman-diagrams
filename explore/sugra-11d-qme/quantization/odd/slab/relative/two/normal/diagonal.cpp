#include "../planes/maps.hpp"
#include "crossing.hpp"

#include "../planes/literal.hpp"
int main() {
  Dims all = dims(-1);
  set<pair<int, int>> groups;
  for (auto &[s, d] : all)
    if (s.q && s.h() < 9)
      groups.emplace(s.r * 100 + s.p * 10 + s.q, s.h());
  for (auto [sec, h] : groups) {
    Dims table = dims(sec);
    vector<Shape> tests;
    for (auto &[s, d] : table)
      if (s.h() == h + 1)
        tests.push_back(s);
    for (int i = int(tests.size()); i > 1; i--)
      swap(tests[i - 1], tests[gen() % i]);
    int good = 0, direct_hits = 0, reordered = 0, prohibited = 0;
    for (auto &g : tests) {
      auto work = plans(g);
      vector<Waves> w{sample(g), sample(g)};
      for (auto &[b, n] : table)
        if (b.h() == h) {
          int cost = 1, u = 1;
          Row profile = b.whole();
          for (int i = 1; i < h; i++) {
            u = profile[i] == profile[i - 1] ? u + 1 : 1;
            cost *= u;
          }
          if (cost > 240)
            continue;
          bool related = false, fast = false, off = false;
          for (auto &[t, seq] : work) {
            related |= t.whole() == profile;
            fast |= (t == b);
            off |= (t != b && possible(b, t));
          }
          if (!related || (good >= 14 && (reordered >= 2 || !off)) ||
              (prohibited >= 4 && !off && !fast))
            continue;
          Basis src(b);
          for (int i = 0; i < 200 && src.cols.empty(); i++)
            src.generate();
          if (src.cols.empty())
            continue;
          Matrix values(1, w.size());
          for (auto &[t, seq] : work)
            if (possible(src, t)) {
              if (t == b)
                diff(src, seq, values, w);
              else {
                Basis v(b);
                if (reassign(src, t, v))
                  diff(v, seq, values, w);
              }
            }
          for (int j = 0; j < int(w.size()); j++) {
            int a = direct(src, g, w[j]);
            if (a != values.a[0][j]) {
              cerr << "mismatch " << b << " -> " << g << " " << a << " vs "
                   << int(values.a[0][j]) << endl;
              return 1;
            }
            good++;
            direct_hits += a != 0;
            reordered += (!fast && a != 0);
            prohibited += (!fast && !off);
          }
        }
      if (good >= 14 && reordered >= 2)
        break;
    }
    assert(direct_hits);
    cout << "sector " << sec << " h " << h << " tests " << good << " hits "
         << direct_hits << " off-diagonal " << reordered << " ruled-out "
         << prohibited << endl;
  }
}
