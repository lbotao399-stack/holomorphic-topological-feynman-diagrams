// Scalar transport support of the diagonal action at 19 and 20 letters.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#ifdef NDEBUG
#error Assertions required
#endif
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr int p = 1009, limit = 900;
using Vec = array<int, limit>;
int rows, first, second, n, q;
int md(long long a) {
  int z = a % p;
  return z < 0 ? z + p : z;
}
int inv(int x) {
  int z = 1;
  for (int k = p - 2; k; k /= 2, x = md(x * x))
    if (k & 1)
      z = md(z * x);
  return z;
}
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 29;
  return x;
}
struct Key {
  array<U, 15> w = {};
  bool operator==(const Key &x) const { return w == x.w; }
};
struct Hash {
  size_t operator()(const Key &y) const {
    U n = 1;
    for (auto x : y.w)
      n = 47 * n + x;
    return mix(n);
  }
};
using Count = unordered_map<Key, int, Hash>;
using Two = array<Vec, 2>;
unordered_map<U, Two> vals;
unordered_map<Key, Vec, Hash> saved;
int size4(U w) { return (67 - __builtin_clzll(w)) / 4; }
void expand(U w, U pre, U suf, int shift, int sign, Two &out) {
  if (w < 16) {
    U comb = pre | ((w | (suf << 4)) << shift);
    for (int i = 0; i < rows; ++i)
      for (int j = 0; j < 2; ++j)
        out[j][i] += sign * int(mix(comb + ((2ULL * i + 1 + j) << 40)) % p);
    return;
  }
  unsigned a = w & 15;
  expand(w >> 4, pre | (a << shift), suf, shift + 4, sign, out);
  expand(w >> 4, pre, (suf << 4) | a, shift, -sign, out);
}
const Two &value(U w) {
  auto [it, fresh] = vals.try_emplace(w);
  if (fresh) {
    it->second = {};
    expand(w, 0, 0, 0, 1, it->second);
    for (auto &x : it->second)
      for (int i = 0; i < rows; ++i)
        x[i] = md(x[i]);
  }
  return it->second;
}
const Vec &eval(const Key &key) {
  auto [it, fresh] = saved.try_emplace(key);
  if (fresh) {
    Vec z, d{};
    z.fill(1);
    for (int k = 0; k < first; ++k) {
      int j = k < second ? 2 * k : second + k;
      U x = key.w[j];
      auto &a = value(x), &ax = value((x << 4) | key.w[14]);
      if (k < second) {
        U y = key.w[j + 1];
        auto &b = value(y), &bx = value((y << 4) | key.w[14]);
        for (int i = 0; i < rows; ++i) {
          int u = md(a[0][i] * b[1][i] - a[1][i] * b[0][i]);
          int v = md(ax[0][i] * b[1][i] - ax[1][i] * b[0][i] +
                     a[0][i] * bx[1][i] - a[1][i] * bx[0][i]);
          d[i] = md(d[i] * u + z[i] * v);
          z[i] = md(z[i] * u);
        }
      } else {
        for (int i = 0; i < rows; ++i) {
          d[i] = md(d[i] * a[0][i] + z[i] * ax[0][i]);
          z[i] = md(z[i] * a[0][i]);
        }
      }
    }
    it->second = d;
  }
  return it->second;
}
struct Plan {
  array<int, 20> pos;
  vector<int> len;
  void use(const array<int, 20> &lab, int sign, Count &out) {
    Key key;
    key.w[14] = lab[pos[0]];
    int q = 1;
    for (int i = 0; i < n; ++i) {
      auto &x = key.w[i];
      int k = len[i];
      for (int j = 0; j < k; ++j)
        x |= U(lab[pos[q++]]) << (4 * j);
      if (k > 1) {
        int a = (x >> (4 * k - 8)) & 15, b = x >> (4 * k - 4);
        if (a == b)
          return;
        if (a > b) {
          x ^= (U(a ^ b) * 17) << (4 * k - 8);
          sign = -sign;
        }
      }
    }
    for (int i = 0; i < 2 * second; i += 2) {
      if (key.w[i] == key.w[i + 1])
        return;
      if (key.w[i] > key.w[i + 1]) {
        swap(key.w[i], key.w[i + 1]);
        sign = -sign;
      }
      for (int j = i; j >= 2 && make_pair(key.w[j], key.w[j + 1]) <
                                    make_pair(key.w[j - 2], key.w[j - 1]);
           j -= 2) {
        swap(key.w[j], key.w[j - 2]);
        swap(key.w[j + 1], key.w[j - 1]);
      }
    }
    sort(key.w.begin() + 2 * second, key.w.begin() + n);
    out[key] += sign;
  }
};
struct Young {
  vector<pair<int, int>> blocks;
  array<int, 20> lab;
  Young(string s) {
    int b = 0;
    for (int j = 0; j < q; ++j) {
      int h = 0;
      for (char ch : s)
        if ((ch >= 'a' ? ch - 'a' + 10 : ch - '0') > j)
          lab[b + h] = h + 1, ++h;
      if (h > 1)
        blocks.push_back({b, h});
      b += h;
    }
    assert(b == q);
  }
  void walk(Plan &a, int k, int sign, Count &out) {
    if (k == blocks.size()) {
      a.use(lab, sign, out);
      return;
    }
    int b = blocks[k].first, h = blocks[k].second;
    auto go = [&](auto &&self, int j, int x) -> void {
      if (j == h - 1) {
        walk(a, k + 1, x, out);
        return;
      }
      for (int i = j; i < h; ++i) {
        swap(lab[b + j], lab[b + i]);
        self(self, j + 1, i == j ? x : -x);
        swap(lab[b + j], lab[b + i]);
      }
    };
    go(go, 0, sign);
  }
};
int main() {
  string shape;
  int total, target, blocks = 0, pivots = 0;
  while (cin >> q >> first >> second >> shape >> total >> target) {
    assert(q == 19 || q == 20);
    assert((first == 6 && second == 6) || (first == 10 && second == 4));
    assert(total == target && target > 0);
    n = first + second;
    rows = target + 5;
    assert(rows <= limit);
    Young y(shape);
    vals.clear();
    saved.clear();
    vector<Vec> piv(rows);
    for (int k = 0; k < target; ++k) {
      Plan a{};
      a.len.assign(n, 1);
      string s;
      cin >> s;
      assert(s.size() == n + q + 1 && s[n] == '/');
      for (int j = 0; j < n; ++j)
        a.len[j] = s[j] - '0';
      for (int j = 0; j < q; ++j)
        a.pos[j] = (s[n + 1 + j] >= 'a' ? 10 + s[n + 1 + j] - 'a'
                                        : s[n + 1 + j] - '0');
      auto b = a.pos;
      sort(b.begin(), b.begin() + q);
      for (int j = 0; j < q; ++j)
        assert(b[j] == j);
      assert(*min_element(a.len.begin(), a.len.end()) >= 1 &&
             accumulate(a.len.begin(), a.len.end(), 0) == q - 1);
      assert(*max_element(a.len.begin(), a.len.end()) <= 8);
      if (vals.size() > 5000)
        vals.clear();
      bool ok = false;
      Count f;
      y.walk(a, 0, 1, f);
      Vec u{};
      for (auto &[key, z] : f)
        if (z) {
          const auto &v = eval(key);
          for (int i = 0; i < rows; ++i)
            u[i] = md(u[i] + 1LL * z * v[i]);
        }
      for (int i = 0; i < rows; ++i)
        if (u[i]) {
          if (piv[i][i]) {
            int z = u[i];
            for (int j = i; j < rows; ++j)
              u[j] = md(u[j] - z * piv[i][j]);
          } else {
            int z = inv(u[i]);
            for (int j = i; j < rows; ++j)
              piv[i][j] = md(u[j] * z);
            ok = true;
            break;
          }
        }
      if (saved.size() > 15000)
        saved.clear();
      assert(ok);
    }
    ++blocks;
    pivots += target;
  }
  assert(cin.eof());
  cout << "transport action " << blocks << " blocks " << pivots
       << " independent columns" << endl;
}
