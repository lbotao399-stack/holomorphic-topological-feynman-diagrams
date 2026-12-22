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
    return letters.at(w);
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
    return words.at(b);
  }
};
using Val = array<int, 112>;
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
           *max_element(len.begin(), len.end()) <= 7);
    assert(accumulate(len.begin(), len.end(), 0) == n);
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
    assert(lab.size() >= 12 && lab.size() <= 18);
  }
  void emit(const Plan &a, int sign, M &f) {
    int m = a.len.size();
    Word w[16];
    int pos = 0;
    for (int j = 0; j < m; j++) {
      int n = a.len[j], u = 0;
      for (int r = 0; r < n; r++)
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
    }
    if (m == 16) {
      Position q{};
      for (int j = 0; j < 16; j++)
        q[j / 8][j % 8] = w[j];
      for (auto &row : q)
        sort(row.begin(), row.begin() + 8);
      if (q[1] < q[0])
        swap(q[0], q[1]);
      f[q] += sign;
      return;
    }
    // Alternate the specified pairs and symmetrize the two rows.
    // In equal rows, a simultaneous swap contributes the same value.
    int b = m == 12 ? 6 : 4;
    for (int j = 0; j < b; j++)
      if (w[2 * j] == w[2 * j + 1])
        return;
    for (int mask = 0; mask < (b == 6 ? 32 : 16); mask++) {
      Position q{};
      for (int j = 0; j < b; j++) {
        int v = (mask >> j) & 1;
        q[0][j] = w[2 * j + v];
        q[1][j] = w[2 * j + 1 - v];
      }
      for (int j = b; j < m - b; j++)
        q[0][j] = w[b + j];
      sort(q[0].begin(), q[0].begin() + m - b);
      sort(q[1].begin(), q[1].begin() + b);
      if (m == 12 && q[1] < q[0])
        swap(q[0], q[1]);
      f[q] += __builtin_parity(mask) ? -sign : sign;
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
int choose(int n, int k) {
  int r = 1;
  for (int i = 0; i < k; i++)
    r = r * (n - i) / (i + 1);
  return r;
}
// Polarized (8,8) and (10,6) values on two rows of eight.
struct Dual {
  Test A, B;
  unordered_map<Position, pair<int, int>, PH> memo;
  pair<int, int> get(const Position &q) {
    auto [it, fs] = memo.try_emplace(q);
    if (!fs)
      return it->second;
    int &x = it->second.first, &y = it->second.second;
    x = mod(16200LL * (A.sym(q[0]).tr() * B.sym(q[1]).tr() +
                       A.sym(q[1]).tr() * B.sym(q[0]).tr()));
    Block a{}, b{};
    int ac[2] = {0, 0};
    int normalization = mod(20160LL * 20160 * inv(mod(128 * 70 * 70)));
    auto go = [&](auto &&self, int j, int i, int h, int c) -> void {
      if (j == 16) {
        if (ac[0] != ac[1] || ac[0] < 4 || ac[0] > 5)
          return;
        Block t{}, v{};
        copy_n(a.begin(), i, t.begin());
        copy_n(b.begin(), h, v.begin());
        sort(t.begin(), t.begin() + i);
        sort(v.begin(), v.begin() + h);
        int m = mod(1LL * c * A.sym(t).tr() * B.sym(v).tr());
        if (i == 8)
          x = mod(x + m * normalization);
        else
          y = mod(y + m);
        return;
      }
      int row = j / 8, o = j % 8, stop = o + 1;
      if (row == 1 && (ac[0] < 4 || ac[0] > 5))
        return;
      while (stop < 8 && q[row][stop] == q[row][o])
        stop++;
      int k = stop - o;
      for (int r = 0; r <= k; r++) {
        if (i + r > 10 || h + k - r > 8 || ac[row] + r > 5 ||
            ac[row] + r + 8 - stop < 4)
          continue;
        for (int z = 0; z < r; z++)
          a[i + z] = q[row][o];
        for (int z = 0; z < k - r; z++)
          b[h + z] = q[row][o];
        ac[row] += r;
        self(self, j + k, i + r, h + k - r, mod(c * choose(k, r)));
        ac[row] -= r;
      }
    };
    go(go, 0, 0, 0, 1);
    return {x, y};
  }
};
int main() {
  int m, need, total = 0;
  string name;
  while (cin >> m >> name >> need) {
    assert(m == 12 || m == 14 || m == 16);
    assert(need > 0 && need <= 36);
    Young y(name);
    int n = y.lab.size();
    Dual t[46];
    for (int j = 0; j < 46; j++) {
      t[j].A.tag = 19 + 2 * j;
      t[j].B.tag = 20 + 2 * j;
    }
    Val piv[112]{};
    for (int l = 0; l < need; l++) {
      Plan plan(n, m);
      M f;
      y.walk(plan, 0, 1, f);
      Val u{};
      for (auto &[q, c] : f)
        if (c) {
          for (int j = 0; j < need + 3; ++j) {
            auto &A = t[j].A;
            auto &B = t[j].B;
            if (m == 16) {
              auto [v, w] = t[j].get(q);
              u[j] = mod(u[j] + 1LL * c * v);
              u[j + need + 3] = mod(u[j + need + 3] + 1LL * c * w);
            } else if (m == 12) {
              u[j] = mod(u[j] + 1LL * c *
                                    (A.sym(q[0]).tr() * B.sym(q[1]).tr() +
                                     A.sym(q[1]).tr() * B.sym(q[0]).tr()));
            } else {
              u[j] = mod(u[j] + 1LL * c * A.sym(q[0]).tr() * B.sym(q[1]).tr());
            }
          }
          if (m == 14) {
            // Move two of the ten words to the second row.
            for (int i = 0; i < 10; ++i)
              for (int k = 0; k < i; ++k) {
                Block x{}, z = q[1];
                z[4] = q[0][i];
                z[5] = q[0][k];
                sort(z.begin(), z.begin() + 6);
                int r = 0;
                for (int b = 0; b < 10; ++b)
                  if (b != i && b != k)
                    x[r++] = q[0][b];
                for (int j = 0; j < need + 3; ++j) {
                  int h = need + 3 + j;
                  u[h] = mod(u[h] +
                             1LL * c * t[j].A.sym(x).tr() * t[j].B.sym(z).tr());
                }
              }
          }
          if (m == 12 && name == "981") {
            // Send two words of each row to a common third four-block.
            for (int i = 0; i < 6; i++)
              for (int k = 0; k < i; k++)
                for (int h = 0; h < 6; h++)
                  for (int g = 0; g < h; g++) {
                    Block w{}, v{}, f{};
                    w[0] = q[0][i];
                    w[1] = q[0][k];
                    w[2] = q[1][h];
                    w[3] = q[1][g];
                    sort(w.begin(), w.begin() + 4);
                    int z = 0;
                    for (int r = 0; r < 6; r++)
                      if (r != i && r != k)
                        v[z++] = q[0][r];
                    z = 0;
                    for (int r = 0; r < 6; r++)
                      if (r != h && r != g)
                        f[z++] = q[1][r];
                    for (int j = 0; j < 2; j++) {
                      int a = j + need + 3;
                      auto &A = t[40 + 2 * j].A, &B = t[40 + 2 * j].B,
                           &C = t[41 + 2 * j].A;
                      int x = A.sym(v).tr() * B.sym(f).tr() +
                              A.sym(f).tr() * B.sym(v).tr();
                      u[a] = mod(u[a] + 1LL * c * x * C.sym(w).tr());
                    }
                  }
          }
        }
      bool fresh = false;
      for (int j = 0; j < 112; j++)
        if (u[j]) {
          if (piv[j][j]) {
            int v = u[j];
            for (int k = j; k < 112; k++)
              u[k] = mod(u[k] - v * piv[j][k]);
          } else {
            int v = inv(u[j]);
            for (int k = j; k < 112; k++)
              piv[j][k] = mod(u[k] * v);
            fresh = true;
            break;
          }
        }
      assert(fresh);
      for (auto &row : t) {
        if (row.A.words.size() > 20000)
          row.A.words.clear();
        if (row.B.words.size() > 20000)
          row.B.words.clear();
      }
    }
    cout << m << " " << n << " " << name << " rank " << need << endl;
    total += need;
  }
  assert(cin.eof());
  cout << "cyclic rank sum " << total << endl;
}
