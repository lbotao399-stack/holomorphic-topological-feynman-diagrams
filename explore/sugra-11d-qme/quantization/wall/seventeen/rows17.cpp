// Length seventeen. Fixed highest-vector tests for the two-row adjoint
// quotient.
#ifdef NDEBUG
#error "Assertions are required"
#endif
#include <algorithm>
#include <array>
#include <cassert>

#include <cstdint>
#include <iostream>

#include <numeric>

#include <unordered_map>
#include <vector>
using namespace std;
constexpr int P = 1009, N = 160;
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
using W = uint32_t;
using Block = array<W, 6>;
using Pairing = array<uint64_t, 6>;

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
// Labels from firstodd onward occur only in the first column.
// Canonical cyclic words carry the alternating sign on these labels.
int firstodd = 16;
int oddRotation(uint64_t &x, int n) {
  if (firstodd == 16) {
    return 1;
  }
  uint64_t prefix = 0;
  int inv = 0, k = 0, bits = 0;
  for (int i = 0; i < n; i++) {
    int q = (x >> (4 * i)) & 15;
    if (q >= firstodd) {
      inv += __builtin_popcount(bits >> (q + 1));
      bits |= 1 << q;
      q = firstodd;
      k++;
    }
    prefix |= uint64_t(q) << (4 * i);
  }
  if (k <= 1) {
    x = prefix;
    return 1;
  }
  auto best = prefix;
  int s = (inv % 2) ? -1 : 1, b = s;
  for (int j = 1; j < n; j++) {
    if ((prefix & 15) == firstodd && k % 2 == 0)
      s = -s;
    prefix = (prefix >> 4) | ((prefix & 15) << (4 * (n - 1)));
    if (prefix < best) {
      best = prefix;
      b = s;
    } else if (prefix == best && b != s)
      b = 0;
  }
  x = best;
  return b;
}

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
constexpr int TABLE = 1024;
Vec htab[6][TABLE]{};
void setup() {
  for (int j = 0; j < 6; ++j)
    for (int t = 0; t < TABLE; ++t)
      for (int i = 0; i < N; ++i)
        htab[j][t][i] = mix(t + ((j * 1000 + i + 1ULL) << 16)) % P;
}
using Trace = array<Vec, 2>;
unordered_map<Block, Trace, Hash> tc;

// Apply fixed linear functionals to symmetrized products in cyclic words.
const Trace &value(Block b) {
  sort(b.begin(), b.end());
  auto [it, newdata] = tc.try_emplace(b);
  if (!newdata)
    return it->second;
  Trace &t = it->second;
  t = {};
  int n = 0;

  for (W w : b)
    if (w) {

      n += len(w);
    }
  vector<W> tail;
  for (auto w : b)
    if (w)
      tail.push_back(w);
  auto head = tail.back();
  tail.pop_back();
  auto hword = expand(head);
  unordered_map<uint32_t, vector<pair<uint64_t, int>>> tbl;
  for (auto w : tail)
    if (!tbl.count(w))
      tbl[w] = expand(w);
  vector<pair<uint64_t, int>> e;
  int copies = 1;
  for (int i = 0; i < tail.size(); ++i) {
    int mult = 1;
    while (i >= mult && tail[i] == tail[i - mult])
      ++mult;
    copies *= mult;
  }
  do {
    e = hword;
    for (auto w : tail) {
      auto &next = tbl[w];
      int l = len(w);
      if (l == 1) {
        for (auto &zz : e)
          zz.first = (zz.first << 4) | w;
      } else {
        auto hold = e;
        e.clear();
        for (auto [x, z] : hold)
          for (auto [y, k] : next)
            e.push_back({(x << (l * 4)) | y, z * k});
      }
    }
    for (auto [x, sgn] : e) {
      int t0 = oddRotation(x, n);
      if (!t0)
        continue;
      sgn *= t0;
      uint64_t h = cyclic(x, n);
      auto code = mix(h) % TABLE;
      auto &v0 = htab[0][code], &v1 = htab[1][code];
      for (int i = 0; i < nrows; i++) {
        t[0][i] += sgn * v0[i];
        t[1][i] += sgn * v1[i];
      }
    }
  } while (next_permutation(tail.begin(), tail.end()));
  for (auto &v : t)
    for (int j = 0; j < nrows; ++j)
      v[j] = mod(1LL * v[j] * copies);
  return t;
}
using Q4 = array<array<int, 12>, 2>;
unordered_map<Block, Q4, Hash> qc;
const Q4 &fourvalue(Block q) {
  auto [it, start] = qc.try_emplace(q);
  auto &v = it->second;
  if (!start)
    return v;
  int n = 0;
  for (int j = 0; j < 4; ++j)
    n += len(q[j]);
  auto A = expand(q[0]), B = expand(q[1]), C = expand(q[2]), D = expand(q[3]);
  array<vector<pair<uint64_t, int>> *, 3> words{&A, &B, &C};
  array<int, 3> seq{0, 1, 2};
  int lens[] = {len(q[0]), len(q[1]), len(q[2])};
  do {
    for (auto [d, z] : D)
      for (auto [a, i] : *words[seq[0]])
        for (auto [b, j] : *words[seq[1]])
          for (auto [c, k] : *words[seq[2]]) {
            uint64_t x =
                ((((d << (4 * lens[seq[0]])) | a) << (4 * lens[seq[1]])) | b)
                    << (4 * lens[seq[2]]) |
                c;
            int sign = i * j * k * z;
            if (firstodd != 16)
              sign *= oddRotation(x, n);
            auto code = mix(cyclic(x, n)) % TABLE;
            auto &g = htab[2][code], &f = htab[4][code];
            for (int r = 0; r < 12; r++) {
              v[0][r] += g[r] * sign;
              v[1][r] += f[r] * sign;
            }
          }
  } while (next_permutation(seq.begin(), seq.end()));
  for (auto &r : v)
    for (int &a : r)
      a = mod(a);
  return v;
}
// Alternate labels in each column of a highest shape. A word uses four
// bits per letter, with the leftmost letter in the least significant digit.
int digit(char c) { return c >= 'a' ? 10 + c - 'a' : c - '0'; }
bool triple_on = false;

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
    assert(n == 17);
  }
  void calculate(const Plan &a, int s, FS &f) const {
    Pairing y{};
    int start = 0;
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
      y[k] = w[0] + (uint64_t(w[1]) << 24);
    }
    sort(y.begin(), y.begin() + 6);
    f[y] += s;
  }
  array<int, 17> smaller{};
  void restrict(const Plan &a) {
    smaller.fill(-1);
    int j = 0;
    auto picks = [&](int i, int j) {
      int u = a.slots[i], v = a.slots[j];
      auto col = [&](int i) {
        return upper_bound(base.begin(), base.end(), i) - base.begin();
      };
      if (!(firstodd < 16 && col(u) == 1) && col(u) == col(v))
        smaller[max(u, v)] = min(u, v);
    };
    for (int k = 0; k < 12; ++k) {
      int r = a.sizes[k];
      j += r;
      if (r > 1)
        picks(j - 2, j - 1);
      if (k % 2 && r == 1 && a.sizes[k - 1] == 1)
        picks(j - 2, j - 1);
    }
  }
  void walk(const Plan &a, int i, int sign, FS &f) {
    if (i == (int)heights.size() || heights[i] == 1) {
      calculate(a, sign, f);
      return;
    }
    int b = base[i], h = heights[i];
    auto rec = [&](auto &&self, int j, int s) -> void {
      if (j == h - 1) {
        if (firstodd < 16 && b == 0 && lab[j] > firstodd &&
            find(lab.begin(), lab.begin() + j, lab[j] - 1) == lab.begin() + j)
          return;
        if (smaller[b + j] < 0 || lab[smaller[b + j]] < lab[b + j])
          walk(a, i + 1, s, f);
        return;
      }
      for (int r = j; r < h; ++r) {
        swap(lab[b + j], lab[b + r]);
        if (!(firstodd < 16 && b == 0 && lab[j] > firstodd &&
              find(lab.begin(), lab.begin() + j, lab[j] - 1) ==
                  lab.begin() + j) &&
            (smaller[b + j] < 0 || lab[smaller[b + j]] < lab[b + j]))
          self(self, j + 1, j == r ? s : -s);
        swap(lab[b + j], lab[b + r]);
      }
    };
    rec(rec, 0, sign);
  }
};
struct Eval {
  array<Vec, 2> out;
};
struct Duo {
  size_t operator()(const array<Block, 2> &x) const {
    return mix(Hash{}(x[0])) ^ Hash {}(x[1]);
  }
};
Eval evaluate(const FS &f) {
  unordered_map<array<Block, 2>, long long, Duo> terms;
  for (auto &[y, c] : f)
    if (c) {
      auto comp = [](W x) {
        unsigned long long r = 0;
        while (x) {
          r += 1ULL << ((x % 16 - 1) * 4);
          x >>= 4;
        }
        return r;
      };
      // Restrict one trace to a choice of six weight spaces.
      auto good = [](unsigned long long r) {
        return r == 0x6 || r == 0x115 || r == 0x26 || r == 0x125 ||
               r == 0x224 || r == 0x11114;
      };
      W side[2][6];
      unsigned long long dif[6], left = 0, tot = 0;
      for (int j = 0; j < 6; ++j) {
        side[0][j] = y[j] & 16777215;
        side[1][j] = y[j] >> 24;
        auto p = comp(side[0][j]), q = comp(side[1][j]);
        left += p;
        tot += p + q;
        dif[j] = q - p;
      }
      for (int k = 0; k < 32; ++k) {
        int b = k ^ (k >> 1);
        if (k) {
          int j = __builtin_ctz(k);
          if (b >> j & 1)
            left += dif[j];
          else
            left -= dif[j];
        }
        if (!good(left) && !good(tot - left))
          continue;
        array<Block, 2> u{};
        for (int i = 0; i < 6; ++i) {
          u[0][i] = side[(b >> i) & 1][i];
          u[1][i] = side[1 - ((b >> i) & 1)][i];
        }
        sort(u[0].begin(), u[0].end());
        sort(u[1].begin(), u[1].end());
        if (u[1] < u[0])
          swap(u[1], u[0]);
        terms[u] += (k % 2) ? -c : c;
      }
    }
  Eval e{};
  for (auto &[b, c] : terms)
    if (c) {

      auto &x = value(b[0]);
      auto &y = value(b[1]);
      for (int i = 0; i < nrows; ++i)
        e.out[0][i] =
            mod(e.out[0][i] +
                1LL * mod(c) * (x[0][i] * y[1][i] + y[0][i] * x[1][i]));
    }
  // In the triple of fours one block is supported on X^4 or the
  // five-letter hook. The remaining two blocks use cyclic functionals.
  if (triple_on) {
    terms.clear();
    for (const auto &[y, c] : f)
      if (c) {
        W u[6][2];
        int nx = 0;
        for (int i = 0; i < 6; i++) {
          u[i][0] = y[i] & 16777215;
          u[i][1] = y[i] >> 24;
          nx += u[i][0] == 1;
        }
        if (nx < 2)
          continue;
        int opposite[4];
        auto go = [&](auto &&self, int i, int used, int single, int left,
                      int right, int sign) -> void {
          if (i == 6) {
            if (used != 4 || (single != 4 && single != 0))
              return;
            assert(left >= 0 && right >= 0);
            for (int side = 0; side < 4; ++side)
              for (int j = 0; j < 4; ++j)
                for (int k = 0; k < j; ++k) {
                  array<Block, 2> b{};
                  b[0][0] = u[left][side & 1];
                  b[1][0] = u[left][1 - (side & 1)];
                  b[0][1] = u[right][side >> 1];
                  b[1][1] = u[right][1 - (side >> 1)];
                  b[0][2] = opposite[j];
                  b[0][3] = opposite[k];
                  int z = 2;
                  for (int l = 0; l < 4; l++)
                    if (l != j && l != k)
                      b[1][z++] = opposite[l];
                  sort(b[0].begin(), b[0].begin() + 4);
                  sort(b[1].begin(), b[1].begin() + 4);
                  if (firstodd == 16 && b[1] < b[0])
                    swap(b[1], b[0]);
                  terms[b] += __builtin_parity(side) ? -sign : sign;
                }
            return;
          }
          if (left == -1)
            self(self, i + 1, used, single, i, right, sign);
          else if (right == -1)
            self(self, i + 1, used, single, left, i, sign);
          if (used == 4)
            return;
          for (int side = 0; side < 2; side++) {
            int v = u[i][side];
            if (v != 1 || single <= 0)
              continue;
            opposite[used] = u[i][1 - side];
            self(self, i + 1, used + 1, single - 1, left, right,
                 side ? -sign : sign);
          }
        };
        // Four first letters in the first fourth power.
        if (nx >= 4)
          go(go, 0, 0, 4, -1, -1, c);
        // The hook on a block of length five.
        for (int i = 0; i < 6; ++i)
          for (int a = 0; a < 2; a++) {
            int x = u[i][a];
            if (x != 0x21 && x != 0x31 && x != 0x32)
              continue;
            int req = x == 0x21 ? 3 : x == 0x31 ? 2 : 1;
            for (int j = 0; j < 6; j++)
              if (j != i)
                for (int b = 0; b < 2; b++)
                  if (u[j][b] == req) {
                    for (int k = 0; k < 6; k++)
                      if (k != i && k != j && u[k][0] == 1)
                        for (int l = 0; l < k; l++)
                          if (l != i && l != j && u[l][0] == 1) {
                            int left = -1, right = -1;
                            for (int h = 0; h < 6; h++)
                              if (h != i && h != j && h != k && h != l) {
                                if (left == -1)
                                  left = h;
                                else
                                  right = h;
                              }
                            opposite[0] = u[i][1 - a];
                            opposite[1] = u[j][1 - b];
                            opposite[2] = u[k][1];
                            opposite[3] = u[l][1];
                            int z = (a ^ b ^ (req == 2)) ? -c : c;
                            go(go, 6, 4, 0, left, right, z);
                          }
                  }
          }
      }
    for (auto &[b, c] : terms)
      if (c) {
        int sign = 1;
        if (firstodd < 16) {
          int mask = 0;
          for (auto word : b[0])
            for (; word; word >>= 4)
              if ((word & 15) >= firstodd)
                mask |= 1 << (word & 15);
          for (auto word : b[1])
            for (; word; word >>= 4)
              if ((word & 15) >= firstodd &&
                  __builtin_parity(mask >> ((word & 15) + 1)))
                sign = -sign;
        }
        auto &x = fourvalue(b[0]), &y = fourvalue(b[1]);
        for (int j = 0; j < min(12, nrows); j++)
          e.out[1][j] =
              mod(e.out[1][j] + 1LL * sign * mod(c) *
                                    (x[0][j] * y[1][j] +
                                     (firstodd == 16 ? x[1][j] * y[0][j] : 0)));
      }
  }
  return e;
}
struct Rank {
  vector<vector<int>> piv;
  int rank = 0;
  Rank(int n) : piv(n) {}
  bool add(vector<int> x) {
    int n = piv.size();
    for (int i = 0; i < n; ++i)
      if (x[i]) {
        if (piv[i].empty()) {
          int k = inv(x[i]);
          for (int j = i; j < n; ++j)
            x[j] = mod(k * x[j]);
          piv[i] = x;
          ++rank;
          return true;
        }
        int k = x[i];
        for (int j = i; j < n; ++j)
          x[j] = mod(x[j] - k * piv[i][j]);
      }
    return false;
  }
};

int main() {
  setup();
  string name;
  int need, compress, third;
  while (cin >> name >> need >> compress >> third) {
    tc.clear();
    qc.clear();
    Shape sh(name);
    firstodd = compress ? max(5, sh.heights[1]) + 1 : 16;
    if (firstodd >= sh.heights[0])
      firstodd = 16;
    nrows = need + 3;
    assert(0 < need && nrows <= N);
    triple_on = third;
    Rank rr(nrows + (third ? min(12, nrows) : 0));
    for (int col = 0; col < need; col++) {
      string u;
      cin >> u;
      assert(u.size() == 30 && u[12] == '/');
      Plan p;
      for (int i = 0; i < 12; ++i)
        p.sizes[i] = digit(u[i]);
      assert(*min_element(p.sizes.begin(), p.sizes.end()) > 0);
      assert(accumulate(p.sizes.begin(), p.sizes.end(), 0) == 17);
      for (int i = 0; i < 17; ++i)
        p.slots.push_back(digit(u[i + 13]));
      auto perm = p.slots;
      sort(perm.begin(), perm.end());
      for (int i = 0; i < 17; i++)
        assert(perm[i] == i);
      FS f;
      sh.restrict(p);
      sh.walk(p, 0, 1, f);
      auto e = evaluate(f);
      vector<int> x(e.out[0].begin(), e.out[0].begin() + nrows);
      if (third)
        x.insert(x.end(), e.out[1].begin(), e.out[1].begin() + min(12, nrows));
      assert(rr.add(x));
    }
    assert(rr.rank == need);
    cout << name << " " << rr.rank << endl;
  }
}
