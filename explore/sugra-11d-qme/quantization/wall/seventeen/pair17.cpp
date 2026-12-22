// q=17, (10,4): cyclic projections to (10,4), (8,6), and (6,4,4).
#ifdef NDEBUG
#error "Assertions are required"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <unordered_map>
#include <vector>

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
using Word = unsigned short;
using Block = array<Word, 10>;
struct Test {
  int tag;
  unordered_map<Word, Mat> letters;
  unordered_map<Block, Mat, Hash> words;
  Mat single(Word w) {
    auto [it, fresh] = letters.try_emplace(w);
    if (fresh) {
      Mat &m = it->second;
      if (w < 16) {
        for (int i = 0; i < d; i++)
          for (int j = 0; j < d; j++)
            m.x[i][j] = mix(10000ULL * tag + 100 * w + 10 * i + j) % p;
      } else {
        auto a = single(w & 15), b = single(w >> 4);
        m = a * b;
        m.add(b * a, -1);
      }
    }
    return it->second;
  }
  Mat sym(Block b) {
    auto [it, fresh] = words.try_emplace(b);
    if (fresh) {
      Mat &m = it->second;
      int n = 0;
      while (n < 10 && b[n])
        n++;
      if (!n) {
        for (int j = 0; j < d; ++j)
          m.x[j][j] = 1;
      } else {
        for (int j = 0; j < n;) {
          int i = j;
          while (j < n && b[i] == b[j])
            ++j;
          Block c = b;
          for (int k = i; k + 1 < n; ++k)
            c[k] = c[k + 1];
          c[n - 1] = 0;
          m.add(sym(c) * single(b[i]), j - i);
        }
      }
    }
    return it->second;
  }
};
using Val = array<int, 48>;
using Position = array<Block, 2>;

struct PH {
  size_t operator()(const Position &x) const {
    return mix(Hash{}(x[0])) ^ Hash {}(x[1]);
  }
};
using M = unordered_map<Position, int, PH>;
int digit(char c) { return c <= '9' ? c - '0' : c - 'a' + 10; }
char hexlab(int i) { return i < 10 ? i + '0' : i - 10 + 'a'; }
struct Plan {
  vector<int> len, perm;
  string str() const {
    string x;
    for (int i : len)
      x += hexlab(i);
    x += '/';
    for (int i : perm)
      x += hexlab(i);
    return x;
  }
};
struct Young {
  vector<int> lab, base, ht;
  Young(string s) {
    for (int j = 0; j < digit(s[0]); ++j) {
      base.push_back(lab.size());
      int h = 0;
      for (auto u : s)
        if (digit(u) > j)
          lab.push_back(++h);
      ht.push_back(h);
    }
    assert(lab.size() == 17);
  }
  void emit(const Plan &a, int sign, M &f) {
    Word w[14];
    int pos = 0;
    for (int j = 0; j < 14; ++j) {
      int n = a.len[j], u = 0;
      for (int r = 0; r < n; ++r)
        u |= lab[a.perm[pos++]] << (4 * r);
      if (n > 1) {
        int l = (u >> (4 * n - 8)) & 15, h = u >> (4 * n - 4);
        if (l == h)
          return;
        if (l > h) {
          u ^= ((l ^ h) * 17) << (4 * n - 8);
          sign = -sign;
        }
      }
      w[j] = u;
      if (j < 8 && j % 2 == 1 && w[j] == w[j - 1])
        return;
    }
    for (int m = 0; m < 16; ++m) {
      Position q{};
      for (int r = 0; r < 4; ++r) {
        int v = (m >> r) & 1;
        q[0][r] = w[2 * r + v];
        q[1][r] = w[2 * r + 1 - v];
      }
      for (int r = 4; r < 10; ++r)
        q[0][r] = w[4 + r];
      sort(q[0].begin(), q[0].end());
      sort(q[1].begin(), q[1].begin() + 4);
      f[q] += __builtin_parity(m) ? -sign : sign;
    }
  }
  void walk(const Plan &a, int i, int sign, M &f) {
    if (i >= ht.size() || ht[i] == 1) {
      emit(a, sign, f);
      return;
    }
    int b = base[i], h = ht[i];
    auto go = [&](auto &&self, int j, int z) -> void {
      if (j == h - 1) {
        walk(a, i + 1, z, f);
        return;
      }
      for (int r = j; r < h; r++) {
        swap(lab[b + j], lab[b + r]);
        self(self, j + 1, r == j ? z : -z);
        swap(lab[b + j], lab[b + r]);
      }
    };
    go(go, 0, sign);
  }
};
int coeffs[5][5][5];
int fact(int n) { return n < 2 ? 1 : fact(n - 1) * n; }
int choose(int n, int k) {
  return k < 0 || k > n ? 0 : fact(n) / fact(k) / fact(n - k);
}
void init() {
  auto pattern = [](long long c, int a, int b, int d) {
    for (int i = 0; i <= a; ++i)
      for (int j = 0; j <= b; ++j) {
        int k = 4 - i - j;
        if (k < 0 || k > d)
          continue;
        int count = mod(1LL * fact(10) * fact(4) / fact(i) / fact(j) / fact(k) /
                        fact(6 - i) / fact(4 - j) / fact(4 - k));
        int h = mod(c * choose(a, i) * choose(b, j) * choose(d, k));
        coeffs[i][j][k] = mod(coeffs[i][j][k] + h * inv(count));
      }
  };
  pattern(420 * 420, 3, 0, 4);
  pattern(168 * 420, 0, 4, 3);
  pattern(168 * 420, 6, 0, 1);
  pattern(20160LL * 20160 / (2 * 3 * 4 * 2 * 8), 3, 2, 2);
}
unordered_map<Position, int, PH> extra;
Test tests[3];
int getextra(const Position &q) {
  auto [it, fresh] = extra.try_emplace(q);
  if (!fresh)
    return it->second;
  int &u = it->second;
  Block B[3]{};
  int used[3]{}, cnt[3]{}, tot[3] = {6, 4, 4};
  auto go = [&](auto &&self, int j, int coeff) -> void {
    if (j == 14) {
      int h = coeffs[cnt[0]][cnt[1]][cnt[2]];
      if (!h)
        return;
      h = mod(h * coeff);
      for (int k = 0; k < 3; k++) {
        Block T = B[k];
        sort(T.begin(), T.begin() + tot[k]);
        h = mod(h * tests[k].sym(T).tr());
      }
      u = mod(u + h);
      return;
    }
    int tail = j >= 10, stop = tail ? 14 : 10;
    auto word = q[tail][j - 10 * tail];
    int j1 = j + 1;
    while (j1 < stop && word == q[tail][j1 - 10 * tail])
      ++j1;
    int n = j1 - j;
    for (int i = 0; i <= n && i + used[0] <= 6; ++i)
      for (int k = 0; k + i <= n && k + used[1] <= 4; ++k) {
        int r = n - i - k;
        if (r + used[2] > 4)
          continue;
        int len[3] = {i, k, r};
        for (int a = 0; a < 3; a++) {
          for (int t = 0; t < len[a]; ++t)
            B[a][used[a]++] = word;
          if (tail)
            cnt[a] += len[a];
        }
        self(self, j1, mod(coeff * choose(n, i) * choose(n - i, k)));
        for (int a = 0; a < 3; a++) {
          used[a] -= len[a];
          if (tail)
            cnt[a] -= len[a];
        }
      }
  };
  go(go, 0, 1);
  return u;
}
int main() {
  init();
  for (int j = 0; j < 3; ++j)
    tests[j].tag = 78 + j;

  string name;
  int need;

  while (cin >> name >> need) {
    assert(need > 0 && need <= 16);
    Young y(name);
    Test t[48];
    for (int j = 0; j < 48; j++)
      t[j].tag = 19 + j;
    Val piv[48]{};
    vector<string> list;
    int count = 0;
    while (list.size() < need) {
      Plan a;
      a.len.assign(14, 1);
      a.perm.resize(17);
      {
        string s;
        cin >> s;
        assert(s.size() == 32 && s[14] == '/');
        for (int j = 0; j < 14; j++)
          a.len[j] = digit(s[j]);
        for (int j = 0; j < 17; j++)
          a.perm[j] = digit(s[j + 15]);
        vector<int> z = a.perm;
        sort(z.begin(), z.end());
        for (int j = 0; j < 17; j++)
          assert(z[j] == j);
        assert(*min_element(a.len.begin(), a.len.end()) > 0 &&
               accumulate(a.len.begin(), a.len.end(), 0) == 17);
      }
      ++count;
      M f;
      y.walk(a, 0, 1, f);
      Val u{};
      for (auto &[q, c] : f)
        if (c) {
          if (name == "a4111")
            u[2 * (need + 3)] = mod(u[2 * (need + 3)] + 1LL * c * getextra(q));
          for (int j = 0; j < need + 3; ++j)
            u[j] = mod(u[j] + 1LL * c * t[2 * j].sym(q[0]).tr() *
                                  t[2 * j + 1].sym(q[1]).tr());
          // Split two positions of the first symmetric row to the second.
          if (name == "a61" || name == "b33" || name == "a52" ||
              name == "962" || name == "a511" || name == "b2211" ||
              name == "9611" || name == "b111111" || name == "a421" ||
              name == "8621" || name == "95111" || name == "9521" ||
              name == "9422" || name == "8522" || name == "941111" ||
              name == "851111" || name == "93221" || name == "85211" ||
              name == "94211" || name == "d31" || name == "c32" ||
              name == "b321" || name == "a4111") {
            for (int i = 0; i < 10; ++i)
              for (int k = 0; k < i; ++k) {
                Block x{}, y = q[1];
                y[4] = q[0][i];
                y[5] = q[0][k];
                sort(y.begin(), y.begin() + 6);
                int r = 0;
                for (int b = 0; b < 10; ++b)
                  if (b != i && b != k)
                    x[r++] = q[0][b];
                for (int j = 0; j < need + 3; ++j)
                  u[need + 3 + j] =
                      mod(u[need + 3 + j] + 1LL * c * t[2 * j].sym(x).tr() *
                                                t[2 * j + 1].sym(y).tr());
              }
          }
        }
      for (int j = 0; j <= 2 * (need + 3); ++j)
        if (u[j]) {
          if (piv[j][j]) {
            int v = u[j];
            for (int k = j; k <= 2 * (need + 3); ++k)
              u[k] = mod(u[k] - v * piv[j][k]);
          } else {
            int v = inv(u[j]);
            for (int k = j; k <= 2 * (need + 3); ++k)
              piv[j][k] = mod(u[k] * v);
            list.push_back(a.str());
            count = 0;
            break;
          }
        }
      assert(count == 0);
      for (int j = 0; j < 2 * (need + 3); ++j)
        if (t[j].words.size() > 20000)
          t[j].words.clear();
    }
    assert(list.size() == need);
    cout << name << " " << need << endl;
  }
}
