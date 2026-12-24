#include "maps.hpp"

int main() {
  auto all = dims(-1);
  int count[2]{};
  map<pair<int, int>, pair<int, int>> totals;
  for (const auto &[g, n] : all) {
    if (g.h() > MID)
      continue;
    assert(g.h() == MID || g.h() == MID - 1);
    auto &v = totals[{g.h(), 100 * g.r + 10 * g.p + g.q}];
    Basis b(g);
    b.build(n);
    assert(int(b.cols.size()) == n);
    v.first++;
    v.second += n;
    count[g.h() - MID + 1] += n;
  }
  for (const auto &[k, v] : totals)
    cout << "h " << k.first << " sector " << k.second << " profiles "
         << v.first << " rank " << v.second << endl;
  assert(count[0] == (MARK ? 57262 : 55495));
  assert(count[1] == (MARK ? 465380 : 197563));
}
