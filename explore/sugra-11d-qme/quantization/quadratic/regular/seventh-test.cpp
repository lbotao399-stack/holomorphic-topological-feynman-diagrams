#include "seventh-border.hpp"
#include <random>
using namespace std;
int main() {
  mt19937 rng(567);
  for (int m : {1, 63, 193, 260, 579})
    for (int n : {50, 192, 256, 600})
      for (int style : {0, 1, 2, 3, 4}) {
        int count = 31;
        vector<uint8_t> x(m * n), used(n), raw;
        vector<uint16_t> test(m * n);
        vector<int> rows(n);
        iota(rows.begin(), rows.end(), 0);
        for (int i = 0; i < n; i++)
          used[i] = (style == 1 && rng() % 4 == 1);
        for (int i = 0; i < m; i++)
          for (int j = 0; j < n; j++) {
            x[i * n + j] = (rng() % 251) * (style != 2 || rng() % 100 < 2) *
                           (style != 3 || j % 3) * (style != 4 || i % 3);
            test[i * n + j] = used[j] ? 0 : x[i * n + j];
          }
        raw = x;
        auto projected = x;
        for (int i = 0; i < m; i++)
          for (int j = 0; j < n; j++)
            if (used[j])
              projected[i * n + j] = 0;
        auto cols = mixed_panel::pivots<251>(test, m, n);
        borderCheck(outerPivots(projected, m, n) == cols);
        Border a;
        a.reduce(x, m, n, rows, used);
        borderCheck(a.pos == cols);
        vector<uint32_t> b(a.k * count);
        for (auto &v : b)
          v = rng() % 251;
        auto target = b;
        a.solve(b, count);
        for (int i = 0; i < m; i++)
          if (a.order[i] >= 0)
            for (int l = 0; l < count; l++) {
              int r = 0;
              for (int j = 0; j < a.k; j++)
                r += raw[i * n + a.pos[j]] * b[j * count + l];
              borderCheck(r % 251 == int(target[a.order[i] * count + l]));
            }
      }
  cout << "100 rectangular rank profile and inverse checks" << endl;
}
