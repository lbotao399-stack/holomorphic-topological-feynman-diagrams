// Single transverse sector. Keep only three-vector wedges made of ghosts.
#include "../bracket/maps.hpp"
int main() {
  for (int h : {7, 8}) {
    int target = 0, actual = 0;
    for (auto &[g, n] : dims(10))
      if (g.h() == h) {
        Basis b(g);
        b.actions.clear();
        erase_if(b.forms, [](auto &t) { return t.mark >= 0; });
        assert(!b.forms.empty());
        for (auto &t : b.forms)
          b.actions.push_back(t.perms(g, g));
        b.build(n);
        actual += b.cols.size();
        target += n;
        cerr << "exterior " << g << " found " << b.cols.size() << "/" << n
             << " " << timer() << endl;
      }
    assert(actual == target && target == (h == 7 ? 16564 : 81278));
    cout << "h " << h << " total " << actual << " / " << target << endl;
  }
}
