// Fixed highest-vector tests for the two-row adjoint quotient.
#include <algorithm>
#include <array>
#include <cassert>

#include <cstdint>
#include <iostream>

#include <numeric>

#include <unordered_map>
#include <vector>
using namespace std;
constexpr int P = 1009, N = 64;
int mod(long long a) {
  int x = a % P;
  return x < 0 ? x + P : x;
}
int inv(int a) {
  int b = 1;
  for (int c = P - 2; c; c >>= 1, a = mod(a * a))
    if (c & 1)
      b = mod(a * b);
  return b;
}
using Vec = array<int, N>;
using W = uint16_t;
using Block = array<W, 6>;
using Pairing = array<uint32_t, 7>;

uint64_t mix(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
struct Hash {
  template <class X, size_t n> size_t operator()(const array<X, n> &a) const {
    uint64_t u = 11;
    for (auto y : a)
      u = u * 0x9e3779b97f4a7c15ULL + y;
    return mix(u);
  }
};
int nrows;

int len(uint64_t x) { return (67 - __builtin_clzll(x)) / 4; }
uint64_t cyclic(uint64_t x, int n) {
  uint64_t y = x;
  for (int i = 1; i < n; ++i) {
    x = (x >> 4) + ((x & 15) << (4 * (n - 1)));
    y = min(y, x);
  }
  return y;
}
vector<pair<uint64_t, int>> expand(uint32_t w) {
  if (w < 16)
    return {{w, 1}};
  int n = len(w);
  vector<pair<uint64_t, int>> out;
  for (auto [x, z] : expand(w >> 4)) {
    out.push_back({(x << 4) + (w & 15), z});
    out.push_back({x + (uint64_t(w & 15) << (4 * (n - 1))), -z});
  }
  return out;
}
using Trace = array<Vec, 6>;
unordered_map<Block, Trace, Hash> tc;
unordered_map<Block, Vec, Hash> splitc;
// Apply fixed linear functionals to symmetrized products in cyclic words.
const Trace &value(Block b) {
  sort(b.begin(), b.end());
  auto [it, newdata] = tc.try_emplace(b);
  if (!newdata)
    return it->second;
  Trace &t = it->second;
  t = {};
  int q = 0, n = 0;
  vector<vector<pair<uint64_t, int>>> c;
  for (W w : b)
    if (w) {
      ++q;
      n += len(w);
      c.push_back(expand(w));
    }
  vector<int> s(q);
  iota(s.begin(), s.end(), 0);
  vector<pair<uint64_t, int>> e = {{0, 1}};
  do {
    e.resize(1);
    e[0] = {0, 1};
    for (auto r : s) {
      auto a = e;
      e.clear();
      for (auto [x, z] : a)
        for (auto [y, k] : c[r])
          e.push_back({(x << len(y) * 4) | y, z * k});
    }
    for (auto [x, sgn] : e) {
      uint64_t h = cyclic(x, n);
      for (int i = 0; i < nrows; ++i) {
        if (q == 6)
          for (int j = 0; j < 2; ++j)
            t[j][i] += sgn * (int)(mix(h + ((17 * i + j + 1ULL) << 40)) % P);
        else
          for (int j = 2; j < 6; ++j)
            if ((q == 2) == (j == 3))
              t[j][i] += sgn * (int)(mix(h + ((17 * i + j + 1ULL) << 40)) % P);
      }
    }
  } while (next_permutation(s.begin() + 1, s.end()));
  for (auto &v : t)
    for (int &i : v)
      i = mod(i);
  return t;
}
const Vec &split(Block b) {
  sort(b.begin(), b.end());
  auto [it, first] = splitc.try_emplace(b);
  if (!first)
    return it->second;
  auto &v = it->second;
  v = {};
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < i; ++j) {
      Block a{}, c{};
      int k = 0, l = 0;
      for (int z = 0; z < 6; ++z)
        if (z == i || z == j)
          a[k++] = b[z];
        else
          c[l++] = b[z];
      auto &e = value(a)[3];
      auto &f = value(c)[2];
      for (int z = 0; z < nrows; ++z)
        v[z] = mod(v[z] + e[z] * f[z]);
    }
  return v;
}
// Alternate labels in each column of a highest shape. A word uses four
// bits per letter, with the leftmost letter in the least significant digit.
int digit(char c) { return c >= 'a' ? 10 + c - 'a' : c - '0'; }
bool action;

struct Plan {
  array<int, 12> sizes;
  vector<int> slots;
};
using FS = unordered_map<Pairing, int, Hash>;
struct Shape {
  vector<int> heights, base, lab;
  int n;
  string name;
  Shape(string s) : name(s) {
    for (int j = 0; j < digit(s[0]); ++j) {
      base.push_back(lab.size());
      int r = 0;
      for (char a : s)
        if (digit(a) > j)
          lab.push_back(++r);
      heights.push_back(r);
    }
    n = lab.size();
  }
  void calculate(const Plan &a, int s, FS &f) const {
    Pairing y{};
    int start = action ? 1 : 0;
    if (action)
      y[6] = lab[a.slots[0]];
    for (int k = 0; k < 6; ++k) {
      W w[2] = {};
      for (int j = 0; j < 2; ++j) {
        int d = a.sizes[k * 2 + j];
        for (int r = 0; r < d; ++r)
          w[j] |= lab[a.slots[start + r]] << (4 * r);
        if (d > 1) {
          int x = (w[j] >> (4 * (d - 2))) & 15, z = w[j] >> (4 * (d - 1));
          if (x == z)
            return;
          if (x > z) {
            s = -s;
            w[j] ^= ((x ^ z) * 17) << (4 * (d - 2));
          }
        }
        start += d;
      }
      if (w[0] == w[1])
        return;
      if (w[0] > w[1]) {
        swap(w[0], w[1]);
        s = -s;
      }
      y[k] = w[0] + (uint32_t(w[1]) << 16);
    }
    sort(y.begin(), y.begin() + 6);
    f[y] += s;
  }
  void walk(const Plan &a, int i, int sign, FS &f) {
    if (i == (int)heights.size() || heights[i] == 1) {
      calculate(a, sign, f);
      return;
    }
    int b = base[i], h = heights[i];
    auto rec = [&](auto &&self, int j, int s) -> void {
      if (j == h - 1) {
        walk(a, i + 1, s, f);
        return;
      }
      for (int r = j; r < h; ++r) {
        swap(lab[b + j], lab[b + r]);
        self(self, j + 1, j == r ? s : -s);
        swap(lab[b + j], lab[b + r]);
      }
    };
    rec(rec, 0, sign);
  }
};
struct Eval {
  array<Vec, 3> out;
};
void triple(array<Block, 3> &b, Vec &v, int s) {
  auto &x = value(b[0])[2];
  auto &y = value(b[1])[4];
  auto &z = value(b[2])[5];
  for (int i = 0; i < nrows; ++i)
    v[i] = mod(v[i] + 1LL * s * x[i] * y[i] * z[i]);
}
// The three fourth powers correspond to two pairs on each triangle edge.
void triangles(const FS &f, Vec &v) {
  for (auto &[y, c] : f)
    if (c) {
      array<int, 6> step = {0, 0, 1, 1, 2, 2};
      do {
        for (int k = 0; k < 64; ++k) {
          array<Block, 3> b{};
          int d[3] = {0, 0, 0};
          for (int i = 0; i < 6; ++i) {
            int x = step[i], z = (x + 1) % 3;
            if (k >> i & 1)
              swap(x, z);
            b[x][d[x]++] = y[i] & 65535;
            b[z][d[z]++] = y[i] >> 16;
          }
          triple(b, v, __builtin_parity(k) ? -c : c);
        }
      } while (next_permutation(step.begin(), step.end()));
    }
}

struct Duo {
  size_t operator()(const array<Block, 2> &x) const {
    return mix(Hash{}(x[0])) ^ Hash {}(x[1]);
  }
};
Eval evaluate(Shape &shape, const Plan &a, bool second) {
  FS f;
  shape.walk(a, 0, 1, f);
  unordered_map<array<Block, 2>, int, Duo> terms;
  for (auto &[y, c] : f)
    if (c) {
      for (int k = 0; k < 32; ++k) {
        array<Block, 2> b{};
        for (int i = 0; i < 6; ++i) {
          auto s = (k >> i) & 1;
          b[s][i] = y[i] & 65535;
          b[s ^ 1][i] = y[i] >> 16;
        }
        sort(b[0].begin(), b[0].end());
        sort(b[1].begin(), b[1].end());
        if (b[1] < b[0])
          swap(b[1], b[0]);
        terms[b] += __builtin_parity(k) ? -c : c;
      }
    }
  Eval e{};
  for (auto &[b, c] : terms)
    if (c) {

      auto &x = value(b[0]);
      auto &y = value(b[1]);
      for (int i = 0; i < nrows; ++i)
        e.out[0][i] = mod(e.out[0][i] +
                          1LL * c * (x[0][i] * y[1][i] + y[0][i] * x[1][i]));
      if (second) {
        auto &v = split(b[0]);
        auto &w = split(b[1]);
        for (int i = 0; i < nrows; ++i)
          e.out[1][i] =
              mod(e.out[1][i] + 1LL * c * (x[0][i] * w[i] + y[0][i] * v[i]));
      }
    }
  if (shape.name == "66111")
    triangles(f, e.out[2]);
  return e;
}
// On the action test, pair each row with a linear functional on tensor
// words. Differentiate the product of six two-by-two determinants.
using Value = array<Vec, 2>;
unordered_map<uint32_t, Value> val;
const Value &fun(uint32_t w) {
  auto [it, fresh] = val.try_emplace(w);
  if (fresh) {
    for (int j = 0; j < 2; ++j)
      for (int i = 0; i < nrows; ++i)
        it->second[j][i] = 0;
    auto ws = expand(w);
    for (auto [z, s] : ws)
      for (int j = 0; j < 2; ++j)
        for (int i = 0; i < nrows; ++i)
          it->second[j][i] =
              mod(it->second[j][i] +
                  s * (int)(mix(z + ((17 * i + j + 1ULL) << 40)) % P));
  }
  return it->second;
}
Vec action_value(Shape &shape, const Plan &a) {
  FS f;
  shape.walk(a, 0, 1, f);
  Vec out{};
  for (auto &[y, c] : f)
    if (c) {
      Vec z{}, d{};
      z.fill(1);
      for (int j = 0; j < 6; ++j) {
        uint32_t p = y[j] & 65535, q = y[j] >> 16;
        auto &x = fun(p);
        auto &u = fun(q);
        auto &x1 = fun((p << 4) + y[6]);
        auto &u1 = fun((q << 4) + y[6]);
        for (int i = 0; i < nrows; ++i) {
          int b = mod(x[0][i] * u[1][i] - x[1][i] * u[0][i]);
          int b1 = mod(x1[0][i] * u[1][i] - x1[1][i] * u[0][i] +
                       x[0][i] * u1[1][i] - x[1][i] * u1[0][i]);
          d[i] = mod(d[i] * b + z[i] * b1);
          z[i] = mod(z[i] * b);
        }
      }
      for (int i = 0; i < nrows; ++i)
        out[i] = mod(out[i] + 1LL * c * d[i]);
    }
  return out;
}
int main() {
  string kind, shape;
  while (cin >> kind >> shape >> nrows) {
    action = (kind == "A");
    assert(action || kind == "D");
    assert(nrows > 0 && nrows <= N);
    Shape sh(shape);
    val.clear();
    tc.clear();
    splitc.clear();
    vector<Vec> columns;
    for (int i = 0; i < nrows; ++i) {
      string record;
      cin >> record;
      assert(record.size() == size_t(13 + sh.n) && record[12] == '/');
      Plan a{};
      int n = 0;
      for (int j = 0; j < 12; ++j) {
        int k = digit(record[j]);
        assert(1 <= k && k <= 4);
        a.sizes[j] = k;
        n += k;
      }
      assert(n + action == sh.n);
      for (size_t j = 13; j < record.size(); ++j)
        a.slots.push_back(digit(record[j]));
      vector<int> order = a.slots;
      sort(order.begin(), order.end());
      for (int j = 0; j < sh.n; ++j)
        assert(order[j] == j);
      Vec out{};
      if (action)
        out = action_value(sh, a);
      else {
        auto e = evaluate(sh, a, shape == "851");
        out = e.out[0];
        if (shape == "851")
          out[0] = e.out[1][0];
        if (shape == "66111")
          out[nrows - 1] = e.out[2][0];
      }
      columns.push_back(out);
    }
    int d = 1;
    for (int i = 0; i < nrows; ++i) {
      int j = i;
      while (j < nrows && !columns[j][i])
        ++j;
      assert(j < nrows);
      if (j != i) {
        swap(columns[j], columns[i]);
        d = -d;
      }
      d = mod(d * columns[i][i]);
      int u = inv(columns[i][i]);
      for (int k = i + 1; k < nrows; ++k) {
        int c = mod(columns[k][i] * u);
        for (int l = i; l < nrows; ++l)
          columns[k][l] = mod(columns[k][l] - c * columns[i][l]);
      }
    }
    assert(d);
    cout << kind << " " << shape << " " << nrows << " " << d << "\n";
  }
}
