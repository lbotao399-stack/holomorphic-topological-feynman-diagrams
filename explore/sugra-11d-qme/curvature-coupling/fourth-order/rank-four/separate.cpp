#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using namespace std;
constexpr int P = 127;
constexpr int N = 16;
using Short = short __attribute__((ext_vector_type(N)));
using Int = int __attribute__((ext_vector_type(N)));

using Word = array<int, 4>;
struct Cov {
  vector<Word> w;
};
struct Side {
  int n;
  vector<Cov> cov;
  vector<int> mask;
  int labels[256];
  void read(int count) {
    n = count;
    for (int x = 0; x < (1 << n); x++)
      if (__builtin_popcount(x) == 4) {
        labels[x] = mask.size();
        mask.push_back(x);
      }
    int r;
    cin >> r;
    assert(0 < r && r <= 512);
    for (int i = 0; i < r; i++) {
      Word h;
      for (int &j : h) {
        cin >> j;
        assert(0 < j && j < (1 << n) && __builtin_popcount(j) == 4);
      }
      array<int, 8> a{0, 1, 2, 3, 4, 5, 6, 7};
      Cov one;
      do {
        Word w;
        int sign = 0;
        for (int j = 0; j < 4; j++) {
          int k = 0;
          for (int t = h[j]; t; t &= t - 1) {
            int p = a[__builtin_ctz(t)];
            sign ^= __builtin_parity(k >> (p + 1));
            k |= 1 << p;
          }
          w[j] = labels[k];
        }
        if (sign)
          w.front() += mask.size();
        one.w.push_back(w);
      } while (next_permutation(a.begin() + 3, a.begin() + n));
      cov.push_back(one);
    }
  }
  void eval(const short *ind, const Short *values, Short *dest) const {
    Short w[140];
    for (unsigned i = 0; i < mask.size(); i++) {
      w[i] = values[ind[i]];
      w[i + mask.size()] = -w[i];
    }
    for (unsigned i = 0; i < cov.size(); i++) {
      Int res{};
      for (auto &t : cov[i].w) {
        Short a = w[t[0]] * w[t[1]], b = w[t[2]] * w[t[3]];
        res +=
            __builtin_convertvector(a, Int) * __builtin_convertvector(b, Int);
      }
      // 120 * 63^4 < 2^31.
      Int y = res % P;
      y -= ((y > P / 2) & P);
      y += ((y < -P / 2) & P);
      dest[i] = __builtin_convertvector(y, Short);
    }
  }
};
using Map = array<short, 105>;
vector<Map> make(const Side &a, const Side &b) {
  int labels[4096];
  int m = 0;
  for (int j = 0; j < 4096; j++)
    if (__builtin_popcount(j) == 4)
      labels[j] = m++;
  assert(m == 495);
  vector<Map> z;
  for (int i = 1; i < 12; i++)
    for (int j = 1; j < 12; j++)
      if (i != j) {
        for (int h = 0; h < 4096; h += 2)
          if (__builtin_popcount(h) == 4 && !(h & (1 << i)) &&
              !(h & (1 << j))) {
            Map x;
            int o = 0;
            for (auto side : {&a, &b}) {
              array<int, 8> idx{0, i, j};
              int q = 3;
              for (int k = 1; k < 12; k++)
                if (k != i && k != j && ((h >> k & 1) == (side == &a)))
                  idx[q++] = k;
              assert(q == side->n);
              for (int mask : side->mask) {
                int sign = 0, lab = 0;
                for (int t = mask; t; t &= t - 1) {
                  int k = idx[__builtin_ctz(t)];
                  sign ^= __builtin_parity(lab >> (k + 1));
                  lab |= 1 << k;
                }
                x[o++] = labels[lab] + sign * 495;
              }
            }
            z.push_back(x);
          }
      }
  return z;
}
void covariants() {
  Side left, right;
  left.read(7);
  right.read(8);
  auto maps = make(left, right);
  int t;
  cin >> t;
  assert(t == 3829);
  vector<array<int, 2>> pairs(t);
  for (auto &k : pairs) {
    cin >> k[0] >> k[1];
    assert(0 <= k[0] && k[0] < int(left.cov.size()));
    assert(0 <= k[1] && k[1] < int(right.cov.size()));
  }
  vector<Int> out(t);
  Short x[512], y[512], vals[990];
  int total;
  cin >> total;
  assert(maps.size() == 13860);
  vector<Int> D(t * 4);
  vector<unsigned char> line(t);

  for (int offset = 0; offset < total; offset += N) {
    Int p[12][4]{};
    for (int h = 0; h < N && offset + h < total; h++) {
      for (auto &z : p)
        for (auto &a : z) {
          int val;
          cin >> val;
          assert(-1 <= val && val <= 1);
          a[h] = val;
        }
    }
    for (int i = 0; i < 12; i++) {
      fill(D.begin(), D.end(), Int{});
      for (int h = 0; h < N; h++)
        for (int j = 0; j < 495; j++) {
          int v = 0;
          if (offset + h < total)
            cin >> v;
          assert(-63 <= v && v <= 63);
          vals[j][h] = v;
          vals[495 + j][h] = -v;
        }
      assert(cin);
      for (int q = 0; q < 11; q++) {
        fill(out.begin(), out.end(), Int{});
        for (int pos = q * 1260; pos < (q + 1) * 1260; pos++) {
          auto &row = maps[pos];
          left.eval(row.data(), vals, x);
          right.eval(row.data() + left.mask.size(), vals, y);
          for (int j = 0; j < t; j++)
            out[j] +=
                __builtin_convertvector(x[pairs[j][0]] * y[pairs[j][1]], Int);
        }
        for (int j = 0; j < t; j++) {
          Int z = out[j] % P;
          for (int k = 0; k < 4; k++)
            D[k * t + j] += z * p[q + (q >= i)][k];
        }
      }
      for (int h = 0; h < N && offset + h < total; h++)
        for (int k = 0; k < 4; k++) {
          for (int j = 0; j < t; j++)
            line[j] = (D[k * t + j][h] % P + P) % P;
          cout.write((char *)line.data(), t);
        }
    }
    cout << flush;
  }
}

// The stored row order makes the pivot diagonal nonzero without swaps.
int ordered_minor() {
  constexpr int n = 3829;
  vector<short> data(n * n);
  vector<unsigned char> bytes(n);
  for (int i = 0; i < n; i++) {
    cin.read((char *)bytes.data(), n);
    assert(cin);
    for (int j = 0; j < n; j++) {
      assert(bytes[j] < P);
      data[i * n + j] = bytes[j];
    }
  }
  int inv[P]{};
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  int d = 1;
  for (int j = 0; j < n; j++) {
    const short *__restrict a = data.data() + j * n;
    assert(a[j]);
    d = d * a[j] % P;
    for (int i = j + 1; i < n; i++) {
      short *__restrict b = data.data() + i * n;
      short scalar = (P - b[j]) * inv[a[j]] % P;
      if (!scalar)
        continue;
      for (int k = j + 1; k < n; k++) {
        short x = b[k] + scalar * a[k];
        // Fold modulo 127 using 128 = 1 (mod 127).
        x = (x & 127) + (x >> 7);
        b[k] = x >= P ? x - P : x;
      }
    }
  }
  return d;
}
int main(int argc, char **argv) {
  if (argc == 1)
    covariants();
  else {
    assert(argc == 2 && string(argv[1]) == "minor");
    cout << ordered_minor() << endl;
  }
}
