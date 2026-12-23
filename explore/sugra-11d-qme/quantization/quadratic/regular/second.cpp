#define ONLY_SYMBOLS
#include "../../../curvature-coupling/third-order/constant-forms/symbols.cpp"
int main() {
  Space<2, 7> g;
  rng.seed(6365);
  int s = 0, n = 0, k;
  while (cin >> k) {
    assert(s <= k);
    while (s < k) {
      g.generate(s);
      ++s;
    }
    const auto &tab = g.table;
    auto col = g.generate(s++);
    for (auto w : col) {
      int sign = 1;
      if (w[0] >= tab.atoms.size()) {
        sign = -1;
        w[0] -= tab.atoms.size();
      }
      cout << k << " " << sign;
      for (int j = 0; j < 4; ++j) {
        auto a = tab.atoms[w[j]];
        assert(a.i == -1);
        cout << " " << a.p << " " << a.a;
      }
      int p[2] = {-1, -1};
      for (int j = 4; j < 6; ++j) {
        auto a = tab.atoms[w[j]];
        assert(a.i >= 0);
        p[a.i] = a.j;
      }
      assert(p[0] >= 0 && p[1] >= 0);
      cout << " " << p[0] << " " << p[1] << "\n";
    }
    ++n;
  }
  assert(n == 496);
}
