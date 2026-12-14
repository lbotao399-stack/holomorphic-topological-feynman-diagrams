// Integer enclosure of the Hepp sum for each signed placement on the cube.
// There are 924 cuts into two sets of six labels. The two subset tables at
// each cut absorb all permutations of the corresponding six lengths.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <map>

using U = std::uint64_t;
using Wide = __uint128_t;
constexpr int all = 4095;
constexpr int count = 15625;
constexpr U unit = U(1) << 44;
struct Atom {
  int first, last;
  U mass, tilted;
};

struct Sum {
  U lo = 0, mid = 0, hi = 0;
  void add(U a, U b, U c) {
    Wide t = Wide(a) * b;
    Wide p = Wide(U(t)) * c + lo;
    lo = U(p);
    Wide q = (t >> 64) * c + (p >> 64) + mid;
    mid = U(q);
    hi += U(q >> 64);
  }
  void print() const {
    std::cout << hi << " " << mid << " " << lo << "\n";
  }
};
int rk[4096], mark[12], P[7]{1};
std::vector<U> prior[2][4096];

int bits(int n) { return __builtin_popcount(n); }

std::vector<U> table(int side, int S) {
  int m = bits(S), edges[6];
  for (int j = 0, h = 0; j < 12; ++j)
    if ((S >> j) & 1)
      edges[h++] = j;
  std::vector<U> result(P[m]);
  for (int k = 0; k < P[m]; ++k) {
    U t = 0;
    int power = 0;
    bool ok = true;
    for (int h = 0; h < m; ++h) {
      int e = edges[h];
      power += mark[e] + 2 * ((k / P[h]) % 5);
      int subindex = k % P[h] + (k / P[h + 1]) * P[h];
      U v = prior[side][S ^ (1 << e)][subindex];
      ok &= v != 0;
      t += v;
    }
    int delta = side ? power - 15 * (5 - rk[all ^ S]) : 15 * rk[S] - power;
    if (ok && delta > 0)
      result[k] = (!side && m == 6) ? t : (2 * t + delta - 1) / delta;
  }
  return result;
}

// Low sixteen bits encode the first subset. High bits encode its complement.
std::array<int, count> pack(int S, int start) {
  std::array<int, count> out{};
  int l = 0, r = 0;
  for (int i = 0; i < start; ++i)
    if ((S >> i) & 1)
      ++l;
    else
      ++r;
  for (int j = 0; j < 6; ++j) {
    int w = (S >> (j + start)) & 1 ? P[l++] : P[r++] << 16;
    for (int i = 0; i < count; ++i)
      out[i] += w * ((i / P[j]) % 5);
  }
  return out;
}
int main(int argc, char **argv) {
  assert(argc == 2);
  for (int j = 1; j <= 6; ++j)
    P[j] = P[j - 1] * 5;
  for (int &q : mark)
    std::cin >> q;
  for (int &q : rk)
    std::cin >> q;
  assert(std::cin && rk[all] == 5);
  std::map<int,U> tilt;
  int n;
  std::cin >> n;
  for (int i = 0; i < n; ++i) {
    int key;
    U val;
    std::cin >> key >> val;
    assert(val <= (U(1) << 48));
    tilt[key] = val;
  }
  assert(std::cin);
  std::vector<Atom> atoms;
  std::ifstream file(argv[1], std::ios::binary);
  std::int32_t code;
  std::int64_t coeff;
  while (file.read((char *)&code, 4)) {
    file.read((char *)&coeff, 8);
    assert(file && 0 <= code && code < 48828125 && coeff < 0 &&
           -coeff < (1LL << 34));
    int omitted = 22;
    for (int z = code; z; z /= 5)
      omitted -= z % 5;
    assert(0 <= omitted && omitted < 5);
    int key = 0, index = code;
    for (int i = 0; i < 12; ++i) {
      int v = mark[i] + 2 * (i == 11 ? omitted : index % 5);
      index /= 5;
      key += (v & 1) ? v << 24 : 1 << (2 * v - 4);
    }
    U tilted = U((Wide(-coeff) * tilt.at(key) + (U(1) << 31) - 1) >> 31);
    atoms.push_back({code % count, code / count + P[5] * omitted,
                     U(-coeff), tilted});
  }
  assert(file.eof() && !atoms.empty() && atoms.size() < (1 << 21));
  for (int side = 0; side < 2; ++side) {
    prior[side][0] = {unit};
    for (int S = 1; S < all; ++S)
      if (bits(S) < 6)
        prior[side][S] = table(side, S);
  }
  Sum sums[4096], tight[4096];
#pragma omp parallel for schedule(dynamic)
  for (int S = 1; S < all; ++S)
    if (bits(S) == 6) {
      auto A = table(0, S), B = table(1, all ^ S);
      auto x = pack(S, 0), y = pack(S, 6);
      Sum acc, acc2;
      U least = ~U(0);
      for (const Atom &v : atoms) {
        int key = x[v.first] + y[v.last];
        U a = A[key & 65535], b = B[key >> 16];
        least = std::min(least, std::min(a, b));
        acc.add(a, b, v.mass);
        acc2.add(a, b, v.tilted);
      }
      assert(least > 0);
      sums[S] = acc;
      tight[S] = acc2;
    }
  for (int S = 1; S < all; ++S)
    if (bits(S) == 6)
      sums[S].print(), tight[S].print();
}
