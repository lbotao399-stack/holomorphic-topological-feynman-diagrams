// One-head spatial support on the six-spinor comparison cone.
// Input consists of the passive minima and seven-dimensional skew-block rows.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

using namespace std;
using Weight = array<int, 5>;
struct Block {
  Weight a;
  int first, second;
};
using Blocks = map<pair<int, int>, vector<Block>>;

static void test(const Blocks &blocks, int h, int c, int strips,
                 const Weight &lower) {
  int N = 11 - h - c;
  int nmin = strips ? strips + 1 : 0;
  int columns = strips ? strips + 1 : 3;
  long long total = 0, keep = 0;
  for (int mask = 0; mask < 8; mask++) {
    int k2 = mask & 1, k3 = (mask >> 1) & 1, k4 = (mask >> 2) & 1,
        k = k2 + k3 + k4;
    for (int j = 0; j <= 2 * N + k + 3; j++)
      for (int n = nmin; n <= 5 * columns; n++) {
        int least = 2 * n + k - 3 - j;
        if (least % 2)
          least++;
        for (int m = least / 2; m <= N - j + k; m++) {
          int base = 2 * m + 3 + j - 2 * n;
          int A = (base + 2) / 3, C = (base + 1) / 3, D = base / 3;
          if (A < k2 || C < k3 || D < k4)
            continue;
          for (int E = 0; E <= N - m - j + k; E++) {
            int d = N - m - j + k - E;
            for (int qc = 0; qc <= E; qc += 2)
              for (int r = 0; r <= qc / 4; r++) {
                int s = qc / 2 - 2 * r;
                int unfilled = 5 - strips - s - r;
                for (int M = (E - qc + 3) / 4; M <= E - qc; M++)
                  for (int W = 0; W <= 2 * M; W++) {
                    for (int Z = max(0, 2 * M - W - E + qc);
                         Z <= min(2 * M - W, C + D - k3 - k4); Z++) {
                      int L = 2 * M - W - Z;
                      for (int y = 0; y <= min(C + D - k3 - k4 - Z, 10); y++) {
                        int V = C + D - k3 - k4 - Z - y;
                        int H = n + y + d + M - W - 1 - m - j;
                        if (H < 0 || H > 10)
                          continue;
                        int G = A - k2 + H - 5 - d;
                        auto it = blocks.find({H, d});
                        if (it == blocks.end() || G < 0)
                          continue;
                        for (const auto &b : it->second) {
                          const auto &a = b.a;
                          if (a[0] > 9 + h || G < b.second || G > b.first + L)
                            continue;
                          int delta = 2 * G - b.first - b.second - L;
                          if ((k2 ? -delta : delta) > 0 ||
                              abs(delta) < b.first - b.second - L)
                            continue;
                          total++;
                          bool possible = true;
                          int have = 0, want = 0;
                          for (int i = 1; i <= unfilled; i++) {
                            have += a[i - 1];
                            want += lower[4 - unfilled + i];
                            int z = have + min(n - nmin, columns * i) +
                                    min(y, 2 * i) + V + min(M * i, M + E - qc) +
                                    s + r * min(3, i);
                            int width = a[i - 1] + min(n - nmin, columns) +
                                        min(y, 2) + V + M + s + r;
                            if (z < want || width < lower[4 - unfilled + i]) {
                              possible = false;
                              break;
                            }
                          }
                          if (!possible)
                            continue;
                          keep++;
                          if (strips || n || c || qc != 4 || r || m > 5 ||
                              (h != 0 && h != 2)) {
                            cerr << "additional position " << h << " " << c
                                 << " " << strips << " " << m << " " << n << " "
                                 << s << " " << r << endl;
                            abort();
                          }
                        }
                      }
                    }
                  }
              }
          }
        }
      }
  }
  cout << h << " " << c << " " << strips << " " << total << " " << keep << '\n';
}

int main() {
  Weight lower[8];
  for (auto &row : lower)
    for (int &i : row)
      cin >> i;
  Blocks blocks;
  int H, d;
  while (cin >> H >> d) {
    Block b;
    for (int &i : b.a)
      cin >> i;
    cin >> b.first >> b.second;
    assert(cin);
    blocks[{H, d}].push_back(b);
  }
  assert(blocks.size() > 20);
  for (int h = 0; h < 8; h++)
    for (int c = 0; c <= 3; c++)
      for (int l = 0; l <= 2; l++) {
        if ((l == 2 && c > 0) || (l == 1 && c > 1))
          continue;
        test(blocks, h, c, l, lower[h]);
      }
}
