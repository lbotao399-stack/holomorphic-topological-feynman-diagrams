#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using namespace std;

constexpr int N = 4;
using Short = short __attribute__((ext_vector_type(N)));
using Int = int __attribute__((ext_vector_type(N)));
using Long = __int128_t __attribute__((ext_vector_type(N)));
using Word = array<int, 4>;
struct Cov {
  vector<Word> w;
};
struct Side {
  int n;
  vector<Cov> cov;
  vector<int> mask;
  int labels[128];
  void read(int count) {
    n = count;
    for (int x = 0; x < (1 << n); x++)
      if (__builtin_popcount(x) == 4) {
        labels[x] = mask.size();
        mask.push_back(x);
      }
    int r;
    cin >> r;
    assert(r > 0 && r <= 256);
    for (int i = 0; i < r; i++) {
      Word h;
      for (int &j : h) {
        cin >> j;
        assert(0 < j && j < (1 << n) && __builtin_popcount(j) == 4);
      }
      array<int, 7> a{0, 1, 2, 3, 4, 5, 6};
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
      } while (next_permutation(a.begin() + 2, a.begin() + n));
      cov.push_back(one);
    }
  }
  void eval(const short *ind, const Short *values, Int *dest) const {
    Short w[70];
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
      dest[i] = res;
    }
  }
};
using Map = array<short, 70>;
vector<Map> make(const Side &a, const Side &b) {
  int labels[2048];
  int m = 0;
  for (int j = 0; j < 2048; j++)
    if (__builtin_popcount(j) == 4)
      labels[j] = m++;
  assert(m == 330);
  vector<Map> z;
  for (int i = 0; i < 11; i++)
    for (int j = 0; j < 11; j++)
      if (i != j) {
        for (int h = 0; h < 2048; h++)
          if (__builtin_popcount(h) == 4 && !(h & (1 << i)) &&
              !(h & (1 << j))) {
            Map x;
            int o = 0;
            for (auto side : {&a, &b}) {
              array<int, 7> idx{i, j};
              int q = 2;
              for (int k = 0; k < 11; k++)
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
                x[o++] = labels[lab] + sign * 330;
              }
            }
            z.push_back(x);
          }
      }
  return z;
}
void emit(__int128_t i) {
  if (i < 0) {
    cout << "-";
    i = -i;
  }
  if (i > 9)
    emit(i / 10);
  cout << int(i % 10);
}
int main() {
  Side left, right;
  left.read(6);
  right.read(7);
  auto maps = make(left, right);
  assert(maps.size() == 13860);
  int t;
  cin >> t;
  vector<array<int, 2>> pairs(t);
  for (auto &k : pairs) {
    cin >> k[0] >> k[1];
    assert(0 <= k[0] && k[0] < int(left.cov.size()));
    assert(0 <= k[1] && k[1] < int(right.cov.size()));
  }
  vector<Long> out(t);
  Int x[256], y[256];
  Short vals[660];
  int total;
  cin >> total;

  for (int offset = 0; offset < total; offset += N) {
    fill(out.begin(), out.end(), Long{});
    for (int h = 0; h < N; h++) {
      for (int j = 0; j < 330; j++) {
        int v = 0;
        if (offset + h < total)
          cin >> v;
        assert(v >= -64 && v <= 64);

        vals[j][h] = v;
        vals[330 + j][h] = -v;
      }
    }
    assert(cin);
    for (auto &row : maps) {
      left.eval(row.data(), vals, x);
      right.eval(row.data() + left.mask.size(), vals, y);
      for (int j = 0; j < t; j++)
        out[j] += __builtin_convertvector(x[pairs[j][0]], Long) *
                  __builtin_convertvector(y[pairs[j][1]], Long);
    }
    for (int h = 0; h < N && offset + h < total; h++) {
      for (auto &z : out) {
        emit(z[h]);
        cout << ' ';
      }
      cout << '\n';
    }
    cout << flush;
  }
}
