// All constant edge velocities. Reuse the twelve insertion coefficients
// at each integrated point to assemble the thirty edge directions.
#include <vector>
int main() {
  prepare();
  int count;
  while (std::cin >> count) {
    std::vector<std::array<F, 4>> samples(count);
    for (auto &s : samples)
      for (auto &slot : s)
        std::cin >> slot.v;
    int graph, tag, D, last;
    std::cin >> graph >> tag >> D >> last;
    int marks[15];
    for (int &m : marks)
      std::cin >> m;
    for (auto &r : cycle)
      for (int i = 1; i < 19; i++) {
        int v;
        std::cin >> v;
        r[i] = v;
      }
    for (int j = 0; j < 2; j++)
      for (int i = 1; i < 19; i++) {
        int v;
        std::cin >> v;
        flow[j][i] = v;
      }
    assert(std::cin);
    constexpr int identity[4] = {0, 1, 2, 3};
    std::cout << tag;
    for (int pt = 1; pt <= last; ++pt) {
      F T[15], factor = F(D).inverse();
      for (int k = 0; k < 15; k++) {
        T[k] = 1 + ((17 * graph + 15485863LL * pt + 491 * k + 83 * k * k) *
                    (129 + 193 * k + 13 * k * graph + pt * 77)) %
                       50003;
        for (int j = 0; j < marks[k]; j++)
          factor = factor * T[k];
      }
      F value[12]{};
      for (auto &row : samples) {
        int index = 1, column = 0;
        for (int k = 0; k < 15; k++) {
          F prev = T[k];
          for (int j = 0; j < marks[k]; j++) {
            F z = T[k] * row[column++];
            t[index++] = prev - z;
            prev = z;
          }
          t[index++] = prev;
        }
        assert(index == 19 && column == 3);
        solve();
        for (int i = 0; i < 12; i++) {
          velocity[i] = 1;
          value[i] += row[3] * density(identity);
          velocity[i] = 0;
        }
      }
      int index = 1;
      for (int e = 0; e < 15; e++) {
        for (int a = 0; a < 2; a++) {
          F v = 0;
          for (int i = 0; i < 6; i++)
            v += value[6 * a + i] * cycle[i][index];
          std::cout << ' ' << (factor * T[e] * v).v;
        }
        index += 1 + marks[e];
      }
    }
    std::cout << '\n' << std::flush;
  }
}
