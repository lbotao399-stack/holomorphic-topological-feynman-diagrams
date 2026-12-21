#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using I = __int128_t;
using A = array<int, 9>;
using B = array<int, 6>;
using W = array<int, 4>;
using D = array<int, 2 * 126>;
struct Orbit {
  B masks;
  vector<array<unsigned char, 6>> rows;
  Orbit(B m, const array<int, 512> &idx) : masks(m) {
    A a{0, 1, 2, 3, 4, 5, 6, 7, 8};
    array<unsigned char, 6> out;
    do {
      int total = 0;
      for (int j = 0; j < 6; j++) {
        int r = 0;
        for (int left = m[j]; left; left &= left - 1) {
          int bit = 1 << a[__builtin_ctz(left)];
          total ^= __builtin_parity(r >> (a[__builtin_ctz(left)] + 1));
          r |= bit;
        }
        out[j] = idx[r];
        assert(idx[r] >= 0);
      }
      if (total)
        out[0] += 126;
      rows.push_back(out);
    } while (next_permutation(a.begin(), a.end()));
  }
  I eval(const D &d) const {
    I result = 0;
    for (auto &r : rows) {
      int64_t x = int64_t(d[r[0]]) * d[r[1]] * d[r[2]];
      int64_t y = int64_t(d[r[3]]) * d[r[4]] * d[r[5]];
      result += I(x) * y;
    }
    return result;
  }
};
void print(I v) {
  if (v < 0) {
    cout << "-";
    v = -v;
  }
  if (v > 9)
    print(v / 10);
  cout << int(v % 10);
}
int main() {
  vector<int> masks;
  array<int, 512> idx{};
  idx.fill(-1);
  for (int i = 0; i < 512; i++)
    if (__builtin_popcount(i) == 4) {
      idx[i] = masks.size();
      masks.push_back(i);
    }
  int n;
  cin >> n;
  vector<D> d(n);
  for (auto &row : d) {
    for (int h = 0; h < 126; h++) {
      cin >> row[h];
      row[h + 126] = -row[h];
      assert(row[h] < 100000 && row[h] > -100000);
    }
  }
  int m;
  cin >> m;
  while (m--) {
    B b;
    for (auto &i : b)
      cin >> i;
    Orbit o(b, idx);
    for (auto &v : d) {
      print(o.eval(v));
      cout << ' ';
    }
    cout << '\n' << flush;
  }
}
