// Extra constant weights and the overlap of two ordinary linear fields.
#define EXTENDED_CONSTANTS
#include "triple-last.cpp"
#undef EXTENDED_CONSTANTS

void linear_overlap() {
  constexpr int n = 300 + 10 * 160;
  Sparse g(n, n);
  Row r;
  for (int i = 0; i < 70 && g.rank < n; i++)
    for (int j = i + 1; j < 70 && g.rank < n; j++)
      for (int a = 0; a < 5; a++)
        for (int b = a + 1; b < 5; b++) {
          r.clear();
          for (auto [l, u] : Qe[i][a])
            for (auto [v, z] : Qe[j][b])
              r.emplace_back(qp(l, v), u * z);
          for (auto [l, u] : Qe[i][b])
            for (auto [v, z] : Qe[j][a])
              r.emplace_back(qp(l, v), -u * z);
          for (auto [l, u] : QQ[i][j])
            r.emplace_back(300 + 160 * pairid(a, b) + l, u);
          g.add(r);
        }
  assert(g.rank == n);
  cout << "linear overlap " << g.rank << endl;
}
int main() {
  cout << "Prime " << P << endl;
  init();
  setup();
  linear_overlap();
  test(1);
  return 0;
}
