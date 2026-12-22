#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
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
struct Mat {
  int x[d][d] = {};
  Mat operator*(const Mat &b) const {
    Mat a;
    for (int i = 0; i < d; i++)
      for (int j = 0; j < d; j++) {
        int s = 0;
        for (int k = 0; k < d; k++)
          s += x[i][k] * b.x[k][j];
        a.x[i][j] = mod(s);
      }
    return a;
  }
  void add(const Mat &b, int sign) {
    for (int i = 0; i < d; i++)
      for (int j = 0; j < d; j++)
        x[i][j] = mod(x[i][j] + sign * b.x[i][j]);
  }
  int tr() const {
    int s = 0;
    for (int j = 0; j < d; j++)
      s += x[j][j];
    return mod(s);
  }
};
struct Hash {
  template <typename T> size_t operator()(const T &k) const {
    U u = 0;
    for (auto t : k)
      u = 2017 * u + t;
    return mix(u);
  }
};
using Word = unsigned;
static_assert(numeric_limits<Word>::digits >= 32);
using Block = array<Word, 10>;
using Position = array<Block, 2>;

struct PH {
  size_t operator()(const Position &x) const {
    return mix(Hash{}(x[0])) ^ Hash {}(x[1]);
  }
};
using M = unordered_map<Position, int, PH>;
int digit(char c) { return c <= '9' ? c - '0' : c - 'a' + 10; }
struct Plan {
  vector<int> len, perm;
  Plan(int n, int m) {
    string s;
    assert(cin >> s);
    assert(s.size() == m + 1 + n && s[m] == '/');
    for (int i = 0; i < m; i++)
      len.push_back(digit(s[i]));
    for (int i = 0; i < n; i++)
      perm.push_back(digit(s[i + m + 1]));
    auto z = perm;
    sort(z.begin(), z.end());
    for (int j = 0; j < n; j++)
      assert(z[j] == j);
    assert(*min_element(len.begin(), len.end()) > 0 &&
           *max_element(len.begin(), len.end()) <= 8);
    assert(accumulate(len.begin(), len.end(), 0) == n);
  }
};
struct Young {
  vector<int> lab, base, ht;
  Young(string s) {
    assert(!s.empty() && s.size() <= 8);
    for (int j = 0; j < digit(s[0]); ++j) {
      base.push_back(lab.size());
      int h = 0;
      for (auto u : s)
        if (digit(u) > j)
          lab.push_back(++h);
      ht.push_back(h);
    }
    assert(lab.size() >= 12 && lab.size() <= 19);
    // The longest allowed word still occupies eight nibbles. Bound the
    // column permutations times at most 32 masks before signed addition.
    int count = 32;
    for (int h : ht)
      for (int j = 2; j <= h; j++) {
        assert(count <= numeric_limits<int>::max() / j);
        count *= j;
      }
  }

  using Key = array<Word, 16>;
  unordered_map<Key, int, Hash> terms;
  int groups[20];
  void make(const Plan &a, int sign) {
    int m = a.len.size();
    Key w{};
    int pos = 0;
    for (int j = 0; j < m; j++) {
      int l = a.len[j];
      Word v = 0;
      for (int r = 0; r < l; r++)
        v |= Word(lab[a.perm[pos++]]) << (4 * r);
      if (l > 1) {
        Word x = (v >> (4 * l - 8)) & 15, y = v >> (4 * l - 4);
        if (x == y)
          return;
        if (x > y)
          v ^= ((x ^ y) * 17) << (4 * l - 8), sign = -sign;
      }
      w[j] = v;
    }
    if (m == 16) {
      sort(w.begin(), w.begin() + 8);
      sort(w.begin() + 8, w.end());
      if (lexicographical_compare(w.begin() + 8, w.end(), w.begin(),
                                  w.begin() + 8))
        rotate(w.begin(), w.begin() + 8, w.end());
    } else {
      int b = m == 12 ? 6 : 4;
      array<pair<Word, Word>, 6> pairs;
      for (int j = 0; j < b; j++) {
        Word x = w[2 * j], y = w[2 * j + 1];
        if (x == y)
          return;
        if (x > y)
          swap(x, y), sign = -sign;
        pairs[j] = {x, y};
      }
      sort(pairs.begin(), pairs.begin() + b);
      for (int j = 0; j < b; j++) {
        w[2 * j] = pairs[j].first;
        w[2 * j + 1] = pairs[j].second;
      }
      sort(w.begin() + 2 * b, w.begin() + m);
    }
    terms[w] += sign;
  }
  void walk(const Plan &a, int i, int sign) {
    if (i >= ht.size() || ht[i] == 1) {
      make(a, sign);
      return;
    }
    int k = base[i], h = ht[i];
    auto generation = [&](auto &&self, int offset, int mask, int s) -> void {
      if (offset == h) {
        walk(a, i + 1, s);
        return;
      }
      int j = k + offset;
      for (int x = 1; x <= h; x++)
        if (!(mask & (1 << x))) {
          bool ok = true;
          // In a column, two positions already skew by construction
          // may be kept ordered, suppressing a common factor two.
          if (groups[j] >= 0)
            for (int t = 0; t < j; t++)
              if (groups[j] == groups[t] &&
                  (lab[t] == x || (t >= k && lab[t] > x))) {
                ok = false;
                break;
              }
          if (!ok)
            continue;
          lab[j] = x;
          self(self, offset + 1, mask | (1 << x),
               __builtin_parity(mask >> (x + 1)) ? -s : s);
        }
    };
    generation(generation, 0, 0, sign);
  }
  void build(const Plan &a, M &f) {
    int m = a.len.size(), b = m == 12 ? 6 : m == 14 ? 4 : 0;
    int k = 0;
    fill(groups, groups + 20, -1);
    for (int j = 0; j < m; j++) {
      int l = a.len[j];
      if (l == 1 && j < 2 * b)
        groups[a.perm[k]] = j / 2;
      if (l > 1)
        groups[a.perm[k + l - 1]] = groups[a.perm[k + l - 2]] = j + 6;
      k += l;
    }
    terms.clear();
    walk(a, 0, 1);
    for (auto &[w, c] : terms)
      if (c) {
        if (m == 16) {
          Position z{};
          for (int i = 0; i < 16; i++)
            z[i / 8][i % 8] = w[i];
          f[z] += c;
          continue;
        }
        // For the equal sixes the functional is row-symmetric.
        // Complementary masks give equal summands.
        for (int mask = 0; mask < (b == 6 ? 32 : 16); mask++) {
          Position q{};
          for (int j = 0; j < b; j++) {
            int x = (mask >> j) & 1;
            q[0][j] = w[2 * j + x];
            q[1][j] = w[2 * j + 1 - x];
          }
          for (int j = b; j < m - b; j++)
            q[0][j] = w[b + j];
          sort(q[0].begin(), q[0].begin() + m - b);
          sort(q[1].begin(), q[1].begin() + b);
          if (m == 12 && q[1] < q[0])
            swap(q[0], q[1]);
          f[q] += __builtin_parity(mask) ? -c : c;
        }
      }
  }
};
int choose(int n, int k) {
  int r = 1;
  for (int i = 0; i < k; i++)
    r = r * (n - i) / (i + 1);
  return r;
}
struct Part {
  int i, j, c;
};
struct Formula {
  int begin, end;
};
struct Program {
  unordered_map<Block, int, Hash> ids;
  unordered_map<Word, int> letters;
  vector<pair<int, int>> operands;
  vector<Formula> f;
  vector<Part> terms;
  vector<Mat> vals, all;
  vector<int> traces;
  Program() {
    ids[Block{}] = 0;
    f.push_back({0, 0});
  }
  int word(Word w) {
    auto it = letters.find(w);
    if (it != letters.end())
      return it->second;
    pair<int, int> pair;
    if (w < 16)
      pair = {-1, int(w)};
    else
      pair = {word(w & 15), word(w >> 4)};
    int id = operands.size();
    operands.push_back(pair);
    letters[w] = id;
    return id;
  }
  // Symmetrized product as a shared expression. Remove one final
  // word, weighted by its number of occurrences in the block.
  int build(const Block &b) {
    auto it = ids.find(b);
    if (it != ids.end())
      return it->second;
    int n = 0;
    while (n < 10 && b[n])
      n++;
    Part a[10];
    int m = 0;
    for (int i = 0; i < n;) {
      int j = i;
      while (i < n && b[i] == b[j])
        i++;
      Block q = b;
      for (int z = j; z < n - 1; z++)
        q[z] = q[z + 1];
      q[n - 1] = 0;
      a[m++] = {build(q), word(b[j]), i - j};
    }
    int id = f.size();
    int off = terms.size();
    f.push_back({off, off + m});
    terms.insert(terms.end(), a, a + m);
    ids[b] = id;
    return id;
  }
  void eval(int tag) {
    vals.resize(operands.size());
    all.resize(f.size());
    traces.resize(f.size());
    all[0] = Mat{};
    for (int i = 0; i < d; i++)
      all[0].x[i][i] = 1;
    for (int k = 0; k < int(operands.size()); k++) {
      auto [i, j] = operands[k];
      if (i < 0) {
        for (int a = 0; a < d; a++)
          for (int b = 0; b < d; b++)
            vals[k].x[a][b] = mix(10000ULL * tag + 100 * j + 10 * a + b) % p;
      } else {
        vals[k] = vals[i] * vals[j];
        vals[k].add(vals[j] * vals[i], -1);
      }
    }
    for (int k = 1; k < int(f.size()); k++) {
      Mat a{};
      for (int z = f[k].begin; z < f[k].end; z++) {
        auto v = terms[z];
        Mat b = all[v.i] * vals[v.j];
        for (int i = 0; i < d; i++)
          for (int j = 0; j < d; j++)
            a.x[i][j] += b.x[i][j] * v.c;
      }
      for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
          a.x[i][j] %= p;
      all[k] = a;
      traces[k] = a.tr();
    }
  }
};
struct Product {
  int i, j, h, c;
};
struct Table {
  Program A, B, C;
  int signature;
  vector<vector<Product>> cols;
  void add(const Position &q, int c, vector<Product> &col) {
    auto push = [&](const Block &x, const Block &y, int mult) {
      col.push_back({A.build(x), B.build(y), 0, mod(1LL * mult * c)});
    };
    if (signature == 66) {
      push(q[0], q[1], 1);
      push(q[1], q[0], 1);
    } else if (signature == 104)
      push(q[0], q[1], 1);
    else if (signature == 86) {
      Block z = q[1];
      for (int i = 0; i < 10; i++)
        for (int j = 0; j < i; j++) {
          Block x{};
          int count = 0;
          for (int u = 0; u < 10; u++)
            if (u != i && u != j)
              x[count++] = q[0][u];
          z[4] = q[0][i];
          z[5] = q[0][j];
          auto y = z;
          sort(y.begin(), y.begin() + 6);
          push(x, y, 1);
        }
    } else if (signature == 88 || signature == 106) {
      // Polarize the two rows separately, grouping equal words.
      int power = (signature == 88 ? 4 : 5);
      int norm = 1;
      if (signature == 88) {
        norm = mod(20160LL * 20160 * inv(mod(128 * 70 * 70)));
        push(q[0], q[1], 16200);
        push(q[1], q[0], 16200);
      }
      Block x{}, y{};
      int ac[2] = {};
      auto split = [&](auto &&self, int pos, int i, int j, int mult) -> void {
        if (pos == 16) {
          assert(ac[0] == power && ac[1] == power);
          Block l{}, r{};
          copy_n(x.begin(), i, l.begin());
          copy_n(y.begin(), j, r.begin());
          sort(l.begin(), l.begin() + i);
          sort(r.begin(), r.begin() + j);
          push(l, r, mod(mult * norm));
          return;
        }
        int b = pos / 8, t = pos % 8, stop = t + 1;
        while (stop < 8 && q[b][stop] == q[b][t])
          stop++;
        int len = stop - t;
        for (int m = 0; m <= len; m++) {
          if (ac[b] + m > power || ac[b] + m + 8 - stop < power)
            continue;
          for (int z = 0; z < m; z++)
            x[i + z] = q[b][t];
          for (int z = 0; z < len - m; z++)
            y[j + z] = q[b][t];
          ac[b] += m;
          self(self, pos + len, i + m, j + len - m, mod(mult * choose(len, m)));
          ac[b] -= m;
        }
      };
      split(split, 0, 0, 0, 1);

    } else if (signature == 444) {
      // Move two slots from each row to a third block.
      Block blocks[3]{};
      int used[3]{};
      auto go = [&](auto &&self, int pos, int mult) -> void {
        if (pos == 12) {
          assert(used[0] == 4 && used[1] == 4 && used[2] == 4);
          Block t = blocks[2];
          sort(t.begin(), t.begin() + 4);
          int index = C.build(t);
          int h = mod(c * mult);
          col.push_back({A.build(blocks[0]), B.build(blocks[1]), index, h});
          col.push_back({A.build(blocks[1]), B.build(blocks[0]), index, h});
          return;
        }
        int row = pos / 6, stop = row ? 12 : 6;
        Word w = q[row][pos % 6];
        int next = pos + 1;
        while (next < stop && q[row][next % 6] == w)
          next++;
        int m = next - pos;
        for (int i = 0; i <= m && used[row] + i <= 4; i++) {
          if (used[row] + i + stop - next < 4 || used[2] + m - i > 4)
            continue;
          for (int z = 0; z < i; z++)
            blocks[row][used[row]++] = w;
          for (int z = i; z < m; z++)
            blocks[2][used[2]++] = w;
          self(self, next, mod(mult * choose(m, i)));
          used[row] -= i;
          used[2] -= m - i;
        }
      };
      go(go, 0, 1);
    } else
      assert(false);
  }
  void build(M &v) {
    vector<Product> col;
    for (auto &[x, y] : v)
      if (mod(y))
        add(x, mod(y), col);
    cols.push_back(std::move(col));
  }
  vector<int> eval(int tag) {
    A.eval(19 + 3 * tag);
    B.eval(20 + 3 * tag);
    if (signature == 444)
      C.eval(21 + 3 * tag);
    vector<int> ans(cols.size());
    int index = 0;
    for (auto &v : cols) {
      long long total = 0;
      for (auto &a : v)
        total += 1LL * a.c * (A.traces[a.i] * B.traces[a.j] % p) *
                 (a.h ? C.traces[a.h] : 1);
      ans[index++] = mod(total);
    }
    return ans;
  }
};
struct Rank {
  vector<vector<int>> piv;
  int rank = 0;
  Rank(int sz) : piv(sz) {}
  bool push(vector<int> v) {
    int n = v.size();
    for (int j = 0; j < n; j++)
      if (v[j]) {
        if (piv[j].empty()) {
          int f = inv(v[j]);
          for (int k = j; k < n; k++)
            v[k] = mod(f * v[k]);
          piv[j] = std::move(v);
          rank++;
          return true;
        }
        int x = v[j];
        for (int k = j; k < n; k++)
          v[k] = mod(v[k] - x * piv[j][k]);
      }
    return false;
  }
};

#ifndef CYCLIC19_LIBRARY
int main() {
  int m, target;
  string shape;
  while (cin >> m >> shape >> target) {
    assert((m == 12 || m == 14 || m == 16) && target > 0 && target <= 342);
    Young y(shape);
    int n = y.lab.size();
    vector<Plan> plans;
    for (int i = 0; i < target; i++)
      plans.emplace_back(n, m);
    Rank test(target);
    auto check = [&](int signature) {
      Table a;
      a.signature = signature;
      for (auto &plan : plans) {
        M v;
        y.build(plan, v);
        a.build(v);
      }
      int count = signature == 444 ? 15 : target + 4;
      for (int tag = 0; tag < count && test.rank < target; tag++)
        test.push(a.eval(tag));
      cout << " " << signature << " " << test.rank;
    };
    cout << m << " " << shape << " " << target;
    check(m == 12 ? 66 : m == 14 ? 104 : 88);
    if (test.rank < target)
      check(m == 12 ? 444 : m == 14 ? 86 : 106);
    cout << endl;
    assert(test.rank == target);
  }
  assert(cin.eof());
}
#endif
