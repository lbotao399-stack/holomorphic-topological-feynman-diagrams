#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <utility>
#include <vector>
using namespace std;
namespace {
using U = uint64_t;
int dim, qty, labels[18], freeIndex[18];
vector<int> startOffset, offset;
vector<U> codes;
vector<int16_t> coefficient;
bool pack = false;
int edges[18][2];
int weight[9];
int powers[24];

void enumerate(int k) {
  if (k == 18) {
    for (int i = 3; i < 9; i++) {
      if (weight[i] & 1)
        return;
      powers[i + 15] = weight[i] / 2;
    }
    U code = 0;
    int c = 0;
    for (int i = 0; i < 18; i++)
      if (freeIndex[i] >= 0) {
        code += U(powers[i]) << (4 * freeIndex[i]);
        c += labels[i] * powers[i];
      }
    int j = c & (dim - 1);
    if (pack)
      codes[offset[j]++] = code;
    else
      startOffset[j + 1]++;
    return;
  }
  int i = edges[k][0], j = edges[k][1];
  int stop = std::min(weight[i], weight[j]);
  for (int v = 0; v <= stop; v++) {
    if (k == 17 || edges[k + 1][0] != i) {
      if (i < 3 ? weight[i] != v : (weight[i] - v) % 2 != 0)
        continue;
    }
    weight[i] -= v;
    weight[j] -= v;
    powers[k] = v;
    enumerate(k + 1);
    weight[i] += v;
    weight[j] += v;
  }
}
} // namespace

#include "kernel.h"
namespace {
F eval(const F x[24]) {
  F M[6][7]{};
  for (int i = 0; i < 6; i++)
    M[i][i] = x[18 + i];
  for (int k = 0; k < 18; k++) {
    int i = edges[k][0] - 3, j = edges[k][1] - 3;
    if (i < 0)
      M[j][6] += x[k];
    else
      M[i][j] = M[j][i] = F(0) - x[k];
  }
  for (int k = 0; k < 6; k++) {
    int i = k;
    while (i < 6 && !M[i][k].nonzero())
      i++;
    assert(i < 6);
    if (i != k)
      std::swap(M[k], M[i]);
    F r = M[k][k].inverse();
    for (int l = k; l <= 6; l++)
      M[k][l] = M[k][l] * r;
    for (i = 0; i < 6; i++)
      if (i != k) {
        r = M[i][k];
        for (int l = k; l <= 6; l++)
          M[i][l] -= r * M[k][l];
      }
  }
  F den = 1;
  for (int i = 0; i < 6; i++)
    for (int l = 0; l < weight[i + 3]; l++)
      den = den * M[i][6];
  for (int k = 0; k < 18; k++) {
    int i = edges[k][0] - 3, j = edges[k][1] - 3;
    t[k + 1] = x[k] * M[j][6] * (i < 0 ? F(1) : M[i][6]);
  }
  solve();
  static const int perm[4] = {0, 1, 2, 3};
  return density(perm) * den.inverse();
}
int corners, light, high, nblocks;
int generator;
int modpow(int x, int k) {
  int r = 1;
  for (; k; k >>= 1, x = U(x) * x % M)
    if (k & 1)
      r = U(r) * x % M;
  return r;
}
void init() {
  int k = 0;
  corners = 0;
  mt19937 rnd(329);
  for (int i = 0; i < 18; i++) {
    int a = edges[i][0];
    corners += a < 3;
    if (a < 3 && edges[i + 1][0] != a)
      freeIndex[i] = -1;
    else
      freeIndex[i] = k++;
    labels[i] = freeIndex[i] < 0 ? 0 : rnd() % dim;
  }
  assert(k == 15 && corners >= 7 && corners <= 10);
  startOffset.assign(dim + 1, 0);
  enumerate(0);
  partial_sum(startOffset.begin(), startOffset.end(), startOffset.begin());
  qty = startOffset.back();
  assert(qty >= 1 && qty < 7000000);
  offset = startOffset;
  codes.resize(qty);
  pack = true;
  enumerate(0);
  light = high = 0;
  light = qty;
  for (int i = 0; i < dim; i++) {
    assert(offset[i] == startOffset[i + 1]);
    int n = offset[i] - startOffset[i];
    light = min(light, n);
    high = max(high, n);
  }
  coefficient.resize(qty);
  nblocks = (high + 15) / 16;
  cerr << "support " << qty << ' ' << dim << ' ' << light << ' ' << high << ' '
       << nblocks << endl;
  prepare();
}
int val(U code, int j) { return int(code >> (4 * j)) & 15; }
int dot(U code, const int *a) {
  U s = 0;
  for (int i = 0; i < 15; i++)
    s += U(val(code, i)) * a[i];
  return int(s % (M - 1));
}
bool separated(const int *a) {
  vector<int> test(high);
  for (int j = 0; j < dim; j++) {
    int n = 0;
    for (int r = startOffset[j]; r < offset[j]; r++)
      test[n++] = dot(codes[r], a);
    sort(test.begin(), test.begin() + n);
    if (adjacent_find(test.begin(), test.begin() + n) != test.begin() + n)
      return false;
  }
  return true;
}
vector<F> grid(const int *a, int sign) {
  vector<F> b(dim * nblocks);
  int root = modpow(generator, (M - 1) / dim);
  assert(modpow(root, dim / 2) == M - 1);
  for (int e = 1; e <= 18; e++) {
    int i = edges[e - 1][0], j = edges[e - 1][1];
    for (int k = 0; k < 6; k++)
      cycle[k][e] = (i == k + 3) - (j == k + 3);
    for (int k = 0; k < 2; k++)
      flow[k][e] = (i == k + 1) - (j == k + 1);
  }
  F initial[24], step[24], shift[24];
  for (int i = 0; i < 24; i++) {
    int j = i >= 18 ? -1 : freeIndex[i];
    int x = j < 0 ? 1 : modpow(generator, a[j]);
    int row[16];
    row[0] = x;
    for (int k = 1; k < 16; k++)
      row[k] = U(row[k - 1]) * x % M;
    initial[i] = F::load(row);
    step[i] = row[15];
    shift[i] = j < 0 ? 1 : modpow(root, labels[i]);
  }
  int rev = 0;
  for (int i = 0; i < dim; i++) {
    F x[24];
    copy_n(initial, 24, x);
    for (int j = 0; j < nblocks; j++) {
      b[rev * nblocks + j] = eval(x) * sign;
      for (int k = 0; k < 24; k++)
        x[k] = x[k] * step[k];
    }
    for (int k = 0; k < 24; k++)
      initial[k] = initial[k] * shift[k];
    for (int s = dim / 2; s; s /= 2)
      if ((rev ^= s) & s)
        break;
  }
  for (int width = 1; width < dim; width *= 2) {
    F step = modpow(root, dim - dim / (2 * width));
    F z = 1;
    for (int i = 0; i < width; i++) {
      for (int lo = i; lo < dim; lo += 2 * width) {
        F *l = &b[lo * nblocks];
        F *r = &b[(lo + width) * nblocks];
        for (int j = 0; j < nblocks; j++) {
          F u = l[j], v = r[j] * z;
          l[j] = u + v;
          r[j] = u - v;
        }
      }
      z = z * step;
    }
  }
  F inv = F(dim).inverse();
  for (auto &x : b)
    x = x * inv;
  return b;
}
// The nodes in a class are distinct and nonzero. Invert the first n moments
// by synthetic division of P(X)=product(X-z) and evaluation of P'(z).
void solveClass(int pos, int n, const vector<int> &z, const F *b) {
  if (!n)
    return;
  vector<int> y(nblocks * 16);
  for (int j = 0; j < nblocks; j++)
    b[j].store(y.data() + 16 * j);
  vector<int> poly(n + 1);
  poly[0] = 1;
  for (int j = 0; j < n; j++) {
    int u = M - z[j];
    for (int k = j + 1; k >= 0; k--)
      poly[k] = (U(poly[k]) * u + (k ? poly[k - 1] : 0)) % M;
  }
  vector<F> p(n + 1), t(n);
  for (int j = 0; j < n; j++)
    t[j] = y[j];
  for (int j = 0; j <= n; j++)
    p[j] = poly[j];
  for (int j = 0; j < n; j += 16) {
    F x = F::load(&z[j]), u = 0, v = 0, d = 0;
    for (int k = n; k > 0; k--) {
      u = u * x + p[k];
      v += u * t[k - 1];
      d = d * x + u;
    }
    F c = v * (d * x).inverse();
    int a[16];
    c.store(a);
    for (int k = 0; k < 16 && k + j < n; k++) {
      int r = a[k] > M / 2 ? a[k] - M : a[k];
      assert(-32768 < r && r < 32768);
      coefficient[pos + j + k] = r;
    }
  }
}
void checkClass(int pos, int n, const vector<int> &z, const F *b) {
  vector<F> y(nblocks);
  for (int j = 0; j < n; j++) {
    int c = coefficient[pos + j];
    if (!c)
      continue;
    int p[16];
    p[0] = z[j];
    for (int k = 1; k < 16; k++)
      p[k] = U(p[k - 1]) * z[j] % M;
    F a = F::load(p) * c, r = p[15];
    for (int k = 0; k < nblocks; k++) {
      y[k] += a;
      a = a * r;
    }
  }
  for (int i = 0; i < nblocks; i++)
    assert(!(y[i] - b[i]).nonzero());
}
void primeCheck(int sign, int trialCount, bool first) {
  assert(M > 1000000000 && M < (1 << 30) && (M - 1) % dim == 0);
  minus_inv = -F::reciprocal();
  assert(unsigned(M) * minus_inv == unsigned(-1));
  mt19937 rnd(M);
  for (int trial = 0; trial < trialCount; trial++) {
    int a[15];
    for (auto &x : a)
      x = 1 + rnd() % (M - 2);
    if (!separated(a))
      continue;
    vector<F> b;
    try {
      b = grid(a, sign);
    } catch (retry) {
      cerr << "pivot " << M << " " << trial << endl;
      continue;
    }
    vector<int> z(high + 16);
    for (int k = 0; k < dim; k++) {
      int p = startOffset[k], n = offset[k] - p;
      for (int i = 0; i < n; i++)
        z[i] = modpow(generator, dot(codes[p + i], a));
      if (n)
        fill_n(z.begin() + n, 16, z[0]);
      const F *y = b.data() + k * nblocks;
      if (first)
        solveClass(p, n, z, y);
      checkClass(p, n, z, y);
    }
    cerr << "checked " << M << " " << trial << endl;
    return;
  }
  abort();
}
int fact(int a) {
  int u = 1;
  for (int i = 1; i <= a; i++)
    u *= i;
  return u;
}
void output() {
  using Pair = pair<U, int64_t>;
  vector<Pair> final;
  int tw = 0, minimum = 0, maximum = 0;
  for (int i = 0; i < qty; i++) {
    int w = coefficient[i];
    if (!w)
      continue;
    tw++;
    minimum = min(minimum, w);
    maximum = max(maximum, w);
    int x[24]{}, remaining[9];
    copy_n(weight, 9, remaining);
    U h = codes[i];
    for (int j = 0; j < 18; j++) {
      int a = edges[j][0], b = edges[j][1];
      x[j] = freeIndex[j] < 0 ? remaining[a] : val(h, freeIndex[j]);
      remaining[a] -= x[j];
      remaining[b] -= x[j];
      assert(remaining[a] >= 0 && remaining[b] >= 0);
    }
    for (int j = 0; j < 6; j++) {
      assert(remaining[j + 3] % 2 == 0);
      x[j + 18] = remaining[j + 3] / 2;
    }
    U key = 0;
    for (int j = corners; j < 24; j++)
      key = (key << (j < 18 ? 4 : 3)) + x[j];
    int64_t c = w;
    for (int j = 0; j < corners; j++)
      c *= fact(x[j]);
    final.push_back({key, c});
  }
  cerr << "lift " << tw << " " << minimum << " " << maximum << endl;
  sort(final.rbegin(), final.rend());
  size_t tot = 0;
  int64_t mass = 0;
  __int128 atOne = 0;
  for (size_t i = 0, j; i < final.size(); i = j) {
    U h = final[i].first;
    int64_t c = 0;
    for (j = i; j < final.size() && final[j].first == h; j++)
      c += final[j].second;
    if (!c)
      continue;
    int x[25];
    assert(c >= INT32_MIN && c <= INT32_MAX);
    x[24] = int(c);
    __int128 val = c;
    for (int k = 23; k >= corners; k--) {
      int bits = k >= 18 ? 3 : 4;
      x[k] = int(h) & ((1 << bits) - 1);
      h >>= bits;
      if (k >= 18) {
        int n = 1;
        for (int t = corners; t < 18; t++)
          n += edges[t][0] == k - 15 || edges[t][1] == k - 15;
        for (int t = 0; t < x[k]; t++)
          val *= n;
      }
    }
    mass += abs(c);
    atOne += val;
    assert(fwrite(x + corners, sizeof(int), 25 - corners, stdout) ==
           size_t(25 - corners));
    tot++;
  }
  assert(atOne >= INT64_MIN && atOne <= INT64_MAX);
  cerr << "factorial " << tot << " " << mass << " " << int64_t(atOne) << endl;
}
} // namespace
int main() {
  for (auto &e : edges)
    cin >> e[0] >> e[1];
  for (auto &x : weight)
    cin >> x;
  int sign, n;
  cin >> dim >> sign >> n;
  assert(dim >= 256 && dim <= 16384 && (dim & (dim - 1)) == 0 &&
         abs(sign) == 1);
  for (int i = 0; i < 9; i++)
    assert(weight[i] >= 0 && weight[i] <= (i < 3 ? 5 : 9));
  init();
  for (int step = 0; step < n; step++) {
    cin >> M >> generator;
    primeCheck(sign, 1024, !step);
  }
  output();
}
