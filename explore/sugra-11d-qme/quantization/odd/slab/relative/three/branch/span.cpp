#include "maps.hpp"

// A square block for each list of excesses at each first nonzero restriction.
// Only the total dimension at fixed primary count comes from the character.
int main(int argc, char **argv) {
  assert(argc == 2);
  int r = atoi(argv[1]);
  assert(r >= 0 && r <= 2);
  auto rows = dims(-1);
  map<int, array<int, 2>> result;
  int total = 0, number = 0;
  for (auto &[s, d] : rows) {
    if (s.r != r || s.h() != 8)
      continue;
    int sector = 100 * r + 10 * s.p + s.q;
    bool ok = false;
    for (unsigned trial = 0; trial < 10 && !ok; trial++) {
      gen.seed(925411 + 10007 * trial + sector * 1000 + number);
      Basis b(s);
      b.build(d, d + d / 8 + 80 + int(trial) * 64);
      assert(int(b.cols.size()) <= d);
      ok = int(b.cols.size()) == d;
    }
    if (!ok) {
      cerr << "incomplete at " << s << " dimension " << d << endl;
      return 1;
    }
    auto &v = result[sector];
    v[0]++;
    v[1] += d;
    number++;
    total += d;
    if (number % 25 == 0)
      cerr << "tested " << number << " blocks, " << total << " independent "
           << timer() << endl;
  }
  for (auto &[i, v] : result)
    cout << "sector " << i << " blocks " << v[0] << " independent " << v[1]
         << endl;
  assert(total == vector<int>({689605, 1606232, 862378})[r]);
  cout << "primary " << r << " dimension " << total << endl;
}
