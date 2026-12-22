// q=17, (5,5,5): evaluate the (6,4,4) signature on fixed highest columns.
#ifdef NDEBUG
#error "Assertions are required"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>

#include <sstream>
#include <vector>
using namespace std;
using U = uint64_t;
using W = unsigned;
using Row = array<W, 5>;
using Rows = array<Row, 3>;
using Values = array<int, 6>;
constexpr int p = 1009;
int mod(long long x) { return (x % p + p) % p; }
int power(int x, int k) {
  int y = 1;
  for (; k; k >>= 1, x = mod(x * x))
    if (k & 1)
      y = mod(y * x);
  return y;
}
int fact(int n) { return n < 2 ? 1 : n * fact(n - 1); }
int falling(int n, int k) { return n < k ? 0 : fact(n) / fact(n - k); }
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  return x ^ (x >> 29);
}
int len(U x) { return (67 - __builtin_clzll(x)) / 4; }
using Terms = vector<pair<U, int>>;
U cat(U a, U b) { return (a << (4 * len(b))) + b; }
Terms bracket(const Terms &a, const Terms &b) {
  Terms out;
  for (auto [x, r] : a)
    for (auto [y, s] : b) {
      out.push_back({cat(x, y), r * s});
      out.push_back({cat(y, x), -r * s});
    }
  return out;
}
Terms lie(U w) {
  return w < 16 ? Terms{{w, 1}} : bracket({{w & 15, 1}}, lie(w >> 4));
}
// A cyclic functional on the first bracket hook after substitution.
Values hook(W x, W y, W z, array<W, 4> d) {
  Values t{};
  array<W, 3> r{x, y, z};
  for (int h = 0; h < 3; h++) {
    auto init = bracket(lie(r[h]), lie(r[(h + 1) % 3]));
    array<Terms, 5> words;
    words[0] = lie(r[(h + 2) % 3]);
    for (int j = 0; j < 4; j++)
      words[j + 1] = lie(d[j]);
    array<int, 5> perm{0, 1, 2, 3, 4};
    do {
      auto rec = [&](auto &&self, int i, U w, int c) -> void {
        if (i == 5) {
          int m = len(w);
          assert(m == 8 || m == 9);
          U v = w;
          for (int j = 1; j < m; j++) {
            w = (w >> 4) | ((w & 15) << (4 * (m - 1)));
            v = min(v, w);
          }
          for (int j = 0; j < 6; j++)
            t[j] += c * int(mix(v + ((j + 1ULL) << 40)) % p);
          return;
        }
        for (auto [a, b] : words[perm[i]])
          self(self, i + 1, cat(w, a), c * b);
      };
      for (auto [a, b] : init)
        rec(rec, 0, a, b);
    } while (next_permutation(perm.begin(), perm.end()));
  }
  for (int &v : t)
    v = mod(v);
  return t;
}
using Counts = array<array<int, 3>, 3>;
map<Counts, int> det4;
// Coefficients of the fourth power of a 3 by 3 determinant.
void dp(int n, Counts c, int s) {
  if (n == 4) {
    det4[c] += s;
    return;
  }
  for (int j = 0; j < 3; j++)
    for (int m : {1, 2}) {
      Counts a = c;
      for (int i = 0; i < 3; i++)
        a[i][(j + i * m) % 3]++;
      dp(n + 1, a, m == 1 ? s : -s);
    }
}
map<array<int, 6>, int> coeffs;
// The two four-traces select four Xs and four Ys.
int scalar(array<int, 6> a) {
  auto [it, fresh] = coeffs.emplace(a, 0);
  if (fresh)
    for (auto &[n, c] : det4) {
      int z = c;
      for (int i = 0; i < 3; i++) {
        z = mod(z * fact(n[i][0]) * falling(a[2 * i], n[i][1]) *
                falling(a[2 * i + 1], n[i][2]));
      }
      it->second = mod(it->second + z);
    }
  return it->second;
}
map<array<W, 7>, Values> cache;
Values value(const Rows &r) {
  Values y{};
  array<int, 6> m{};
  int a = 0, b = 0;
  for (int i = 0; i < 3; i++)
    for (auto w : r[i]) {
      a += w == 1;
      b += w == 2;
      if (w == 1 || w == 2)
        m[2 * i + w - 1]++;
    }
  if (a < 4 || b < 4)
    return y;
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++)
      for (int k = 0; k < 5; k++) {
        array<W, 3> t{r[0][i], r[1][j], r[2][k]};
        if (t[0] == t[1] || t[0] == t[2] || t[1] == t[2])
          continue;
        auto z = m;
        for (int h = 0; h < 3; h++)
          if (t[h] <= 2)
            z[2 * h + t[h] - 1]--;
        int s = scalar(z);
        if (!s)
          continue;
        array<W, 4> tail{};
        int u = 0, a1 = 4, b1 = 4;
        for (int h = 0; h < 3; h++) {
          bool skip = false;
          for (auto w : r[h]) {
            if (!skip && w == t[h]) {
              skip = true;
              continue;
            }
            if (w == 1 && a1) {
              --a1;
              continue;
            }
            if (w == 2 && b1) {
              --b1;
              continue;
            }
            assert(u < 4);
            tail[u++] = w;
          }
        }
        assert(u == 4);
        sort(tail.begin(), tail.end());
        for (int h = 0; h < 3; h++)
          for (int l = h + 1; l < 3; l++)
            if (t[h] > t[l]) {
              swap(t[h], t[l]);
              s = -s;
            }
        array<W, 7> key{t[0], t[1], t[2], tail[0], tail[1], tail[2], tail[3]};
        auto [it, fresh] = cache.emplace(key, Values{});
        if (fresh)
          it->second = hook(t[0], t[1], t[2], tail);
        for (int h = 0; h < 6; h++)
          y[h] = mod(y[h] + s * it->second[h]);
      }
  return y;
}
map<array<int, 9>, int> dcoef;
// Mark a bracket and a singleton in the first four-trace.
int extra(array<int, 9> key) {
  auto [it, fresh] = dcoef.emplace(key, 0);
  if (fresh)
    for (auto &[n, c] : det4) {
      int z = c;
      for (int i = 0; i < 3; i++) {
        int t = key[6 + i];
        if (t > n[i][1]) {
          z = 0;
          break;
        }
        z = mod(z * fact(n[i][0]) * falling(key[2 * i], n[i][1] - t) *
                falling(key[2 * i + 1], n[i][2]) * falling(n[i][1], t));
      }
      it->second = mod(it->second + z);
    }
  return it->second;
}
Values nextvals(const Rows &r) {
  Values out{};
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++)
      for (int k = 0; k < 5; k++) {
        array<W, 3> t{r[0][i], r[1][j], r[2][k]};
        if (t[0] == t[1] || t[0] == t[2] || t[1] == t[2])
          continue;
        int sign = 1;
        for (int h = 0; h < 3; h++)
          for (int l = h + 1; l < 3; l++)
            if (t[h] > t[l]) {
              swap(t[h], t[l]);
              sign = -sign;
            }
        int bars[3] = {i, j, k};
        for (int p = 0; p < 15; p++)
          if (p % 5 != bars[p / 5]) {
            int v = r[p / 5][p % 5];
            if (v != 0x21 && v != 0x31 && v != 0x32)
              continue;
            int c = v == 0x21 ? 3 : v == 0x31 ? 2 : 1;
            for (int q = 0; q < 15; q++)
              if (q % 5 != bars[q / 5] && r[q / 5][q % 5] == c) {
                array<int, 9> n{};
                n[6 + p / 5]++;
                n[6 + q / 5]++;
                array<W, 4> tail{};
                int a = 2, b = 4, u = 0;
                for (int z = 0; z < 15; z++)
                  if (z % 5 != bars[z / 5] && z != p && z != q) {
                    W x = r[z / 5][z % 5];
                    if (x <= 2)
                      n[(z / 5) * 2 + x - 1]++;
                    if (x == 1 && a) {
                      --a;
                      continue;
                    }
                    if (x == 2 && b) {
                      --b;
                      continue;
                    }
                    if (u < 4)
                      tail[u++] = x;
                  }
                if (a || b)
                  continue;
                int s = sign * (c == 2 ? -1 : 1) * extra(n);
                if (!s)
                  continue;
                sort(tail.begin(), tail.end());
                array<W, 7> key{t[0],    t[1],    t[2],   tail[0],
                                tail[1], tail[2], tail[3]};
                auto [it, fresh] = cache.emplace(key, Values{});
                if (fresh)
                  it->second = hook(t[0], t[1], t[2], tail);
                for (int h = 0; h < 6; h++)
                  out[h] = mod(out[h] + s * it->second[h]);
              }
          }
      }
  return out;
}
struct Plan {
  array<int, 15> sizes{};
  vector<int> perm;
  string str() const {
    string s;
    for (int i : sizes)
      s += i + '0';
    s += '/';
    for (int j : perm)
      s += (j < 10 ? j + '0' : j - 10 + 'a');
    return s;
  }
};
struct Shape {
  vector<int> lab, base, ht;
  Shape(string x) {
    for (int i = 0; i < x[0] - 48; i++) {
      base.push_back(lab.size());
      int h = 0;
      for (char c : x)
        if (c - 48 > i)
          lab.push_back(++h);
      ht.push_back(h);
    }
    assert(lab.size() == 17);
  }
  map<Rows, int> terms;
  void walk(const Plan &a, int i, int s) {
    if (i == ht.size() || ht[i] == 1) {
      int pos = 0;
      Rows r{};
      for (int j = 0; j < 15; j++) {
        int n = a.sizes[j];
        auto &w = r[j / 5][j % 5];
        for (int t = 0; t < n; t++)
          w |= lab[a.perm[pos++]] << (4 * t);
        if (n > 1) {
          int b = (w >> (4 * (n - 2))) & 15, c = w >> (4 * (n - 1));
          if (b == c)
            return;
          if (b > c) {
            s = -s;
            w ^= ((b ^ c) * 17) << (4 * (n - 2));
          }
        }
      }
      for (auto &q : r)
        sort(q.begin(), q.end());
      for (int j = 0; j < 3; j++)
        for (int k = j + 1; k < 3; k++) {
          if (r[j] == r[k])
            return;
          if (r[j] > r[k]) {
            s = -s;
            swap(r[j], r[k]);
          }
        }
      terms[r] += s;
      return;
    }
    int b = base[i], h = ht[i];
    auto loop = [&](auto &&self, int j, int t) -> void {
      if (j == h - 1) {
        walk(a, i + 1, t);
        return;
      }
      for (int k = j; k < h; k++) {
        swap(lab[b + j], lab[b + k]);
        self(self, j + 1, j == k ? t : -t);
        swap(lab[b + j], lab[b + k]);
      }
    };
    loop(loop, 0, s);
  }
};
int main() {
  dp(0, {}, 1);
  string name;
  int need;
  while (cin >> name >> need) {
    Shape shape(name);
    array<Values, 6> piv{};
    vector<string> cols;
    assert(0 < need && need <= 3);
    for (int col = 0; col < need; ++col) {
      Plan c;
      string line;
      cin >> line;
      assert(line.size() == 33 && line[15] == '/');
      for (int i = 0; i < 15; ++i)
        c.sizes[i] = line[i] - '0';
      assert(*min_element(c.sizes.begin(), c.sizes.end()) > 0 &&
             accumulate(c.sizes.begin(), c.sizes.end(), 0) == 17);
      for (int i = 16; i < 33; ++i)
        c.perm.push_back(line[i] >= 'a' ? line[i] - 'a' + 10 : line[i] - '0');
      auto order = c.perm;
      sort(order.begin(), order.end());
      for (int i = 0; i < 17; ++i)
        assert(order[i] == i);
      shape.terms.clear();
      shape.walk(c, 0, 1);
      Values v{};
      for (auto &[r, k] : shape.terms)
        if (k) {
          auto t = value(r);
          if (name == "755") {
            auto u = nextvals(r);
            for (int i = 0; i < 3; i++)
              t[i + 3] = u[i];
          }
          for (int j = 0; j < 6; j++)
            v[j] = mod(v[j] + 1LL * k * t[j]);
        }
      for (int j = 0; j < 6; j++)
        if (v[j]) {
          if (piv[j][j]) {
            int z = v[j];
            for (int k = j; k < 6; k++)
              v[k] = mod(v[k] - z * piv[j][k]);
          } else {
            int z = power(v[j], p - 2);
            for (int k = j; k < 6; k++)
              piv[j][k] = mod(v[k] * z);
            cols.push_back(c.str());
            break;
          }
        }
    }
    assert(cols.size() == need);
    cout << name << " " << need << endl;
  }
}
