#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
#include <iostream>
using namespace std;
using U = uint64_t;
constexpr int p = 1009, d = 4;
int mod(long long a) {
  int r = a % p;
  return r < 0 ? r + p : r;
}
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 29;
  return x;
}
int inv(int x) {
  int z = 1;
  for (int k = p - 2; k; k /= 2, x = mod(x * x))
    if (k & 1)
      z = mod(z * x);
  return z;
}
struct Hash {
  template <typename T> size_t operator()(const T &k) const {
    U u = 0;
    for (auto t : k)
      u = 2017 * u + t;
    return mix(u);
  }
};
using Word = U;
using Block = array<Word, 10>;
int digit(char c) { return c <= '9' ? c - '0' : c - 'a' + 10; }
struct Plan {
  vector<int> len, perm;
  Plan(int n, int m) {
    string s;
    assert(cin >> s);
    assert(s.size() == size_t(m + 1 + n) && s[m] == '/');
    for (int i = 0; i < m; i++)
      len.push_back(digit(s[i]));
    for (int i = 0; i < n; i++)
      perm.push_back(digit(s[i + m + 1]));
    auto z = perm;
    sort(z.begin(), z.end());
    for (int j = 0; j < n; j++)
      assert(z[j] == j);
    assert(*min_element(len.begin(), len.end()) > 0 &&
           *max_element(len.begin(), len.end()) <= 10);
    assert(accumulate(len.begin(), len.end(), 0) == n);
  }
};
struct Young {
  vector<int> lab, base, ht;
  Young(string s, bool external) {
    for (int j = 0; j < digit(s[0]); ++j) {
      base.push_back(lab.size());
      int h = 0;
      for (auto u : s)
        if (digit(u) > j)
          lab.push_back(++h);
      ht.push_back(h);
    }
    assert((lab.size() == (external ? 18 : 20) ||
            lab.size() == (external ? 19 : 21)) && s.size() <= 8 &&
           !ht.empty() && ht.size() <= 19);
  }
};
struct VM {
  uint16_t a[d * d]{};
  void addprod(const VM &x, const VM &y, int c) {
    assert(-1 <= c && c <= 10);
    for (int i = 0; i < d; i++)
      for (int j = 0; j < d; j++) {
        unsigned v = 0;
        for (int k = 0; k < d; k++)
          v += x.a[d * i + k] * y.a[d * k + j];
        a[d * i + j] = mod(a[d * i + j] + int(v) * c);
      }
  }
  int dot(const VM &y) const {
    int v = 0;
    for (int i = 0; i < d; i++)
      for (int j = 0; j < d; j++)
        v += a[i * d + j] * y.a[j * d + i];
    return v % p;
  }
};

VM lie(const VM &x, const VM &y) {
  VM u;
  u.addprod(x, y, 1);
  u.addprod(y, x, -1);
  return u;
}
using Line = vector<VM>;
struct Grid {
  int count, offset;
  unordered_map<Word, Line> words;
  unordered_map<Block, Line, Hash> sym;
  unordered_map<Block, int, Hash> ids;
  vector<uint16_t> vals;
  Grid(int count, int offset) : count(count), offset(offset) {}
  const Line &word(Word w) {
    auto [it, fresh] = words.try_emplace(w);
    auto &l = it->second;
    if (fresh) {
      l.resize(count);
      if (w < 16) {
        for (int t = 0; t < count; t++)
          for (int k = 0; k < d * d; k++)
            l[t].a[k] = mix(10000ULL * (offset + 2 * t) + 100 * w + k) % p;
      } else {
        auto &x = word(w & 15), &y = word(w >> 4);
        for (int t = 0; t < count; t++) {
          l[t].addprod(x[t], y[t], 1);
          l[t].addprod(y[t], x[t], -1);
        }
      }
    }
    return l;
  }
  // Sum all orderings of a sorted multiset, with multiplicities.
  const Line &partial(const Block &b, int n) {
    if (n == 1)
      return word(b[0]);
    auto [it, fresh] = sym.try_emplace(b);
    auto &l = it->second;
    if (fresh) {
      l.resize(count);
      for (int i = 0; i < n;) {
        int j = i;
        while (i < n && b[i] == b[j])
          i++;
        Block c = b;
        for (int k = j; k < n - 1; k++)
          c[k] = c[k + 1];
        c[n - 1] = 0;
        auto &x = partial(c, n - 1), &y = word(b[j]);
        for (int t = 0; t < count; t++)
          l[t].addprod(x[t], y[t], i - j);
      }
    }
    return l;
  }
  // Cyclicity permits fixing the last entry up to one factor n.
  int put(const Block &b, int n) {
    auto [it, fresh] = ids.try_emplace(b, ids.size());
    if (fresh) {
      Block c = b;
      c[n - 1] = 0;
      auto &x = partial(c, n - 1), &y = word(b[n - 1]);
      for (int t = 0; t < count; t++)
        vals.push_back(x[t].dot(y[t]));
    }
    return it->second;
  }
};
struct Rank {
  vector<vector<uint16_t>> piv;
  int rank = 0;
  Rank(int sz) : piv(sz) {}
  bool push(const vector<int> &v) {
    vector<unsigned> a(v.begin(), v.end());
    int n = v.size();
    assert(n < 4100);
    for (int i = 0; i < n; i++) {
      int x = a[i] % p;
      if (!x)
        continue;
      if (!piv[i].size()) {
        piv[i].resize(n);
        int y = inv(x);
        for (int j = i; j < n; j++)
          piv[i][j] = mod((a[j] % p) * y);
        rank++;
        return true;
      }
      auto u = piv[i].data();
      unsigned t = p - x;
      for (int j = i + 1; j < n; j++)
        a[j] += t * u[j];
    }
    return false;
  }
};
using W = U;
using Code = array<W, 13>;
using Row = array<uint16_t, 64>;

struct Side {
  Grid grid;
  unordered_map<Code, Row, Hash> store;
  int width, bsize, len;
  bool lower;

  using Pair = array<W, 12>;
  unordered_map<Pair, Row, Hash> low;
  // The last two words are the transferred partners for the double commutator.
  const Row &lowered(Pair v) {
    int r = bsize - 2;
    sort(v.begin() + r, v.begin() + r + 2);
    auto [it, fresh] = low.try_emplace(v);
    if (!fresh)
      return it->second;
    auto &row = it->second;
    auto &y = grid.word(v[r]), &z = grid.word(v[r + 1]);
    for (int i = 0; i < r;) {
      int j = i;
      while (i < r && v[i] == v[j])
        i++;
      if (v[j] == v[r])
        continue;
      Block rest{};
      for (int k = 0; k < r - 1; k++)
        rest[k] = v[k + (k >= j)];
      auto &q = grid.word(v[j]), &u = grid.partial(rest, r - 1);
      for (int h = 0; h < width; h++) {
        auto t = lie(lie(q[h], y[h]), z[h]);
        row[h] = mod(row[h] + (i - j) * u[h].dot(t));
      }
    }
    return row;
  }

  Side(int w, int off, int n, int m = 6, bool b = false)
      : grid(w, off), width(w), bsize(m), len(n), lower(b) {}
  void bound() {
    if (low.size() > 90000)
      low.clear();
    if (grid.words.size() > 16000)
      grid.words.clear();
    if (grid.sym.size() > 19000)
      grid.sym.clear();
    if (grid.ids.size() > 100000) {
      grid.ids.clear();
      grid.vals.clear();
    }
    if (store.size() > 75000)
      store.clear();
  }
  struct Step {
    int i, j, c, last;
  };
  const Row &get(const Code &key) {
    auto [it, fresh] = store.try_emplace(key);
    if (!fresh)
      return it->second;
    auto &ans = it->second;
    int masks[21] = {}, delta = 0;
    Step s[21];
    int n = 0;
    // The last key entry holds the allocated row labels, by column.
    U bits = key[12];
    for (int i = 0; i < bsize; ++i) {
      for (W a = key[i]; a; a >>= 5) {
        int c = (a & 31) - 1;
        s[n++] = {i, delta, c, !int(a >> 5)};
        delta += 4;
      }
      delta = 0;
    }
    int num[21] = {};
    for (int j = 0; j < n; j++)
      num[s[j].c]++;
    for (int i = 0; i < len; i++)
      for (int u = 0; u < num[i]; u++) {
        masks[i] |= 1 << (bits & 7);
        bits >>= 3;
      }
    assert(!bits && n <= 19);
    array<long long, 64> v{};
    Pair words{};
    // Alternate the allocated labels independently inside each Young column.
    auto walk = [&](auto &&self, int k, int sign) -> void {
      if (k == n) {
        if (lower) {
          Pair temp = words;
          sort(temp.begin(), temp.begin() + bsize - 2);
          auto &val = lowered(temp);
          for (int h = 0; h < width; h++)
            v[h] += sign * val[h];
          return;
        }
        Block target{};
        copy(words.begin(), words.begin() + bsize, target.begin());
        sort(target.begin(), target.begin() + bsize);
        int ix = grid.put(target, bsize);
        for (int h = 0; h < width; h++)
          v[h] += sign * grid.vals[ix * width + h];
        return;
      }
      auto [i, j, c, last] = s[k];
      int avail = masks[c];
      for (int w = avail; w; w &= w - 1) {
        int bit = w & -w, t = __builtin_ctz(bit) + 1;
        U label = U(t) << j;
        int m = __builtin_parity(avail & (bit - 1)) ? -sign : sign;
        if (last && j > 0) {
          int x = (words[i] >> (j - 4)) & 15;
          if (x == t)
            continue;
          if (x > t)
            label ^= (U(x ^ t) * 17) << (j - 4), m = -m;
        }
        masks[c] ^= bit;
        words[i] ^= label;
        self(self, k + 1, m);
        masks[c] ^= bit;
        words[i] ^= label;
      }
    };
    walk(walk, 0, 1);
    for (int j = 0; j < width; j++)
      ans[j] = mod(v[j]);
    return ans;
  }
};

struct Engine {
  Young &y;
  int w, mode, col[21], kk;
  Side A, B, C;
  struct T {
    int a, b, c, sign;
  };
  vector<T> alloc[21][10][10];

  // Modes 0,1,2 give (6,6), (4,4,4), then the double commutator on (6,4).
  // Modes 3,4,5 give (10,4), (8,6), then the double commutator on (10,2).
  static int length(int kind, int side) {
    constexpr int sizes[6][2] = {{6, 6},  {4, 4}, {8, 4},
                                 {10, 4}, {8, 6}, {12, 2}};
    return sizes[kind][side];
  }
  Engine(Young &sh, int width, int a, int b, int c, int kind)
      : y(sh), w(width), mode(kind),
        A(width, 19, sh.ht.size(), length(kind, 0), kind == 5 || kind == 2),
        B(width, 20, sh.ht.size(), length(kind, 1)), C(1, 17, sh.ht.size(), 4) {
    kk = y.ht.size();
    // Assign the distinct labels of each column to its three blocks.
    // Record the sign of putting the three sorted subsets in block order.
    for (int j = 0; j < kk; j++) {
      for (int i = y.base[j]; i < y.base[j] + y.ht[j]; i++)
        col[i] = j;
      int all = (1 << y.ht[j]) - 1;
      for (int x = all;; x = (x - 1) & all) {
        if (!(x & ~a))
          for (int z = all ^ x;; z = (z - 1) & (all ^ x)) {
            int t = all ^ x ^ z;
            if (!(z & ~b) && !(t & ~c)) {
              int parity = 0;
              for (int k = x; k; k &= k - 1)
                parity ^= __builtin_parity((z | t) & ((k & -k) - 1));
              for (int k = z; k; k &= k - 1)
                parity ^= __builtin_parity(t & ((k & -k) - 1));
              alloc[j][__builtin_popcount(x)][__builtin_popcount(z)].push_back(
                  {x, z, t, parity ? -1 : 1});
            }
            if (!z)
              break;
          }
        if (!x)
          break;
      }
    }
  }
  void bound() {
    A.bound();
    B.bound();
    C.bound();
  }
  int m[3] = {};
  int pos[3][12] = {};
  W patterns[14] = {};
  int off[15] = {};
  using Vec = vector<long long>;
  int mask;
  static U insert(U x, int t) {
    for (int i = t; i; i &= i - 1)
      x = x * 8 + __builtin_ctz(i);
    return x;
  }
  void test(const Plan &z, int parity, Vec &total) {
    // A length-two external metric must be distinguished from this one.
    if (mode == 5 && y.lab.size() < 20 &&
        z.len[pos[1][0]] + z.len[pos[1][1]] == 2)
      return;
    // Reorder the original Young-column positions into block order first.
    int num[3][21] = {}, seen[21] = {};
    Code key[3]{};
    for (int r = 0; r < 3; r++) {
      int singles = 0;
      auto cmp = [&](int a, int b) { return patterns[a] < patterns[b]; };
      int size = mode == 2 ? 6 : 10;
      sort(pos[r], pos[r] + min(m[r], size), cmp);
      if (m[r] == size + 2)
        sort(pos[r] + size, pos[r] + size + 2, cmp);
      for (int l = 0; l < m[r]; l++) {
        if (l == size)
          singles = 0;
        int x = pos[r][l];
        W pat = patterns[x];
        if (pat < 32) {
          int bit = 1 << pat;
          if (singles & bit)
            return;
          singles |= bit;
        }
        key[r][l] = pat;
        for (int j = off[x]; j < off[x + 1]; j++) {
          int v = z.perm[j], c = col[v], i = v - y.base[c];
          parity ^= __builtin_parity(seen[c] >> (i + 1));
          seen[c] |= 1 << i;
          num[r][c]++;
        }
      }
    }

    for (int j = 0; j < kk; j++)
      if (alloc[j][num[0][j]][num[1][j]].empty())
        return;
    auto walk = [&](auto &&self, int j, int sign, U x, U z, U g) -> void {
      if (j >= 0) {
        for (auto t : alloc[j][num[0][j]][num[1][j]]) {
          self(self, j - 1, sign * t.sign, insert(x, t.a), insert(z, t.b),
               insert(g, t.c));
        }
        return;
      }
      if (mode == 1) {
        key[2][12] = W(g);

        sign *= C.get(key[2])[0];
        if (!sign)
          return;
      }
      key[0][12] = W(x);

      key[1][12] = W(z);

      auto &u = A.get(key[0]), &v = B.get(key[1]);
      for (int h = 0; h < w; h++) {
        int q = mod(sign * u[h]);
        if (!q)
          continue;
        for (int k = 0; k < w; k++)
          total[h * w + k] += q * v[k];
      }
    };
    walk(walk, kk - 1, parity ? -1 : 1, 0, 0, 0);
  }
  vector<int> eval(const Plan &z) {
    Vec total(w * w);
    for (int j = 0; j < (mode >= 3 ? 14 : 12); j++) {
      off[j + 1] = off[j] + z.len[j];
      W a = 0;
      for (int i = off[j]; i < off[j + 1]; i++)
        a |= W(col[z.perm[i]] + 1) << (5 * (i - off[j]));
      patterns[j] = a;
    }
    // Swapping a pair of singletons in the same column leaves the
    // signed summand unchanged. Omit the same factor on every signature.
    mask = 0;
    for (int j = 0; j < (mode >= 3 ? 4 : 6); j++)
      if (patterns[2 * j] != patterns[2 * j + 1] || patterns[2 * j] >= 32)
        mask |= 1 << j;
    if (mode == 2) {
      for (int u = mask;; u = (u - 1) & mask) {
        for (int t = 0; t < 64; t++)
          if (__builtin_popcount(t) == 4) {
            m[0] = 6;
            m[1] = m[2] = 0;
            for (int j = 0; j < 6; j++) {
              int x = pos[0][j] = 2 * j + ((u >> j) & 1), side = (t >> j) & 1;
              pos[side][m[side]++] = x ^ 1;
            }
            test(z, __builtin_parity(u), total);
          }
        if (!u)
          break;
      }
    } else if (mode >= 3) {
      // Each of four paired slots contributes to both rows. The six
      // unpaired slots permit every choice of the two moved to (8,6).
      for (int u = mask;; u = (u - 1) & mask) {
        if (mode == 5) {
          for (int choose = 0; choose < 16; choose++)
            if (__builtin_popcount(choose) == 2) {
              m[0] = 10;
              m[1] = m[2] = 0;
              for (int k = 0; k < 4; k++) {
                pos[0][k] = 2 * k + ((u >> k) & 1);
                int side = (choose >> k) & 1;
                pos[side][m[side]++] = pos[0][k] ^ 1;
              }
              for (int k = 0; k < 6; k++)
                pos[0][k + 4] = k + 8;
              test(z, __builtin_parity(u), total);
            }
        } else
          for (int j = 0; j < 64; j++)
            if (__builtin_popcount(j) == (mode == 4 ? 2 : 0)) {
              m[0] = m[1] = 4;
              m[2] = 0;
              for (int k = 0; k < 4; k++) {
                pos[0][k] = 2 * k + ((u >> k) & 1);
                pos[1][k] = pos[0][k] ^ 1;
              }
              for (int k = 0; k < 6; k++) {
                int b = (j >> k) & 1;
                pos[b][m[b]++] = k + 8;
              }
              test(z, __builtin_parity(u), total);
            }
        if (!u)
          break;
      }
    } else if (!mode) {
      for (int u = mask;; u = (u - 1) & mask) {
        m[0] = m[1] = 6;
        m[2] = 0;
        for (int j = 0; j < 6; j++) {
          pos[0][j] = 2 * j + ((u >> j) & 1);
          pos[1][j] = pos[0][j] ^ 1;
        }
        test(z, __builtin_parity(u), total);
        if (!u)
          break;
      }
    } else {
      // Edges 01, 02 and 12. The chosen orientation of an edge
      // assigns its two endpoints to the two corresponding blocks.
      int pair[3] = {};
      int side[3][6] = {};
      int singles[3] = {};
      auto go = [&](auto &&self, int j, int parity) -> void {
        if (j == 6) {
          for (int i = 0; i < 3; i++)
            copy(side[i], side[i] + m[i], pos[i]);
          test(z, parity, total);
          return;
        }
        for (int k = 0; k < 3; k++)
          if (pair[k] < 2) {
            int i = (k == 2), h = k ? 2 : 1;
            pair[k]++;
            for (int s = 0; s <= ((mask >> j) & 1); s++) {
              int a = 2 * j + s, b = a ^ 1;
              int l = patterns[a] < 32 ? 1 << patterns[a] : 0,
                  r = patterns[b] < 32 ? 1 << patterns[b] : 0;
              if ((singles[i] & l) || (singles[h] & r))
                continue;
              singles[i] |= l;
              singles[h] |= r;
              side[i][m[i]++] = a;
              side[h][m[h]++] = b;
              self(self, j + 1, parity ^ s);
              m[i]--;
              m[h]--;
              singles[i] ^= l;
              singles[h] ^= r;
            }
            pair[k]--;
          }
      };
      go(go, 0, 0);
    }
    vector<int> out;
    for (auto a : total)
      out.push_back(mod(a));
    return out;
  }
};

int main(int argc, char **argv) {
  bool external = argc == 2 && string(argv[1]) == "--external";
  assert(argc == 1 || external);
  string name;
  int slots, t, a, b, w1, a1, b1, w2, a2, b2, c;
  while (cin >> slots >> name >> t >> a >> b >> w1 >> a1 >> b1 >> w2 >> a2 >>
         b2 >> c) {
    assert((slots == 12 || slots == 14) && t > 0);

    Young y(name, external);
    if (external && slots == 12)
      assert(w2 == 0);
    int w = 1;
    while (w * w < t + 8)
      w++;
    assert(w <= 64 && w1 >= 0 && w1 <= 64 && w2 >= 0 && w2 <= 64);
    int d0 = slots == 12 ? 0 : 3;
    Engine e(y, w, a, b, 0, d0), f(y, w1, a1, b1, c, d0 + 1),
        g(y, w2, a2, b2, 0, d0 + 2);
    int size = w * w + w1 * w1 + w2 * w2;
    Rank rank(size);
    for (int i = 0; i < t; i++) {
      Plan z(y.lab.size(), slots);
      auto v = e.eval(z);
      if (w1) {
        auto q = f.eval(z);
        v.insert(v.end(), q.begin(), q.end());
      }
      if (w2) {
        auto q = g.eval(z);
        v.insert(v.end(), q.begin(), q.end());
      }
      assert(rank.push(v));
      e.bound();
      f.bound();
      g.bound();
    }
    assert(rank.rank == t);
    int u = 0, v = 0;
    for (int i = 0; i < size; i++)
      if (!rank.piv[i].empty()) {
        if (i < w * w)
          u++;
        if (i < w * w + w1 * w1)
          v++;
      }
    cout << name << " " << t << (slots == 12 ? " 66 " : " 104 ") << u
         << (slots == 12 ? " 444 " : " 86 ") << v
         << (slots == 14 ? " 1002 " : " 64 ") << rank.rank << endl;
  }
  assert(cin.eof());
}
