// Merge integer marked polynomials on a common graph modulo automorphisms.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <vector>
using namespace std;
using I = int64_t;
using U = uint64_t;
using Wide = __int128_t;
using Weight = array<I, 3>;
struct Item {
  U code;
  I value;
};
struct Source {
  int section, dist, marks[3];
  Weight weights;
  vector<array<int, 12>> maps;
  void read(int target) {
    int n;
    cin >> section >> dist;
    for (int &x : marks)
      cin >> x;
    for (auto &w : weights)
      cin >> w;
    cin >> n;
    maps.resize(n);
    for (auto &perm : maps) {
      for (int &x : perm)
        cin >> x;
      assert(perm[dist] == target);
    }
    assert(cin && n > 0);
  }
};
int main(int argc, char **argv) {
  assert(argc == 4);
  int target = stoi(argv[1]), first = stoi(argv[2]), last = stoi(argv[3]);
  int ns;
  size_t count;
  cin >> count;
  cin >> ns;
  assert(1 <= ns && ns < 256);
  vector<Source> sources(ns);
  for (auto &s : sources)
    s.read(target);
  assert(cin.get() == '\n');
  int endian = 1;
  assert(*reinterpret_cast<char *>(&endian));
  vector<Item> items;
  items.reserve(count);
  for (int j = 0; j < ns; j++) {
    auto &S = sources[j];
    int idx = -1;
    while (true) {
      int code;
      assert(fread(&code, 4, 1, stdin) == 1);
      if (code < 0)
        break;
      I coeff;
      assert(fread(&coeff, 8, 1, stdin) == 1 && coeff);
      assert(idx < code && code < 48828125);
      idx = code;
      int exponent[12], h = 22;
      for (int i = 0; i < 11; i++) {
        h -= exponent[i] = code % 5;
        code /= 5;
      }
      assert(0 <= h && h <= 4);
      exponent[11] = h;
      swap(exponent[S.section], exponent[11]);
      for (int x : S.marks)
        exponent[x]++;
      if (exponent[S.dist] < first || exponent[S.dist] > last)
        continue;
      U best = ~U(0);
      for (auto &perm : S.maps) {
        U key = 0;
        for (int i = 0; i < 12; i++)
          key |= U(exponent[i]) << (4 * perm[i]);
        best = min(key, best);
      }
      items.push_back({(best << 8) | U(j), coeff});
    }
  }
  assert(items.size() == count);
  assert(cin.eof() || cin.peek() == EOF);
  sort(items.begin(), items.end(),
       [](auto &a, auto &b) { return a.code < b.code; });
  size_t counts[3][2]{}, rows = 0;
  for (size_t q = 0; q < items.size();) {
    U key = items[q].code >> 8;
    Wide w[3]{};
    do {
      auto [code, val] = items[q++];
      auto &src = sources[code & 255];
      for (int k = 0; k < 3; k++)
        w[k] += Wide(val) * src.weights[k];
    } while (q < items.size() && (items[q].code >> 8) == key);
    if (!w[0] && !w[1] && !w[2])
      continue;
    assert(fwrite(&key, 8, 1, stdout) == 1);
    for (int k = 0; k < 3; k++) {
      I y = I(w[k]);
      assert(w[k] == y);
      if (y)
        counts[k][y > 0]++;
      assert(fwrite(&y, 8, 1, stdout) == 1);
    }
    rows++;
  }
  assert(!fflush(stdout));
  cerr << rows;
  for (auto &pair : counts)
    cerr << " " << pair[0] << " " << pair[1];
  cerr << endl;
}
