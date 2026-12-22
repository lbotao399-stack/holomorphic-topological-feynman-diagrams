// Action on six Lie words, two excess letters, four rows
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>

#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr int p = 1009, limit = 268;
using Vec = array<int, limit>;
int rows, first, second, third, n, totalN;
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
  array<unsigned, 8> w = {};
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
using Four = array<Vec, 4>;
unordered_map<unsigned, Four> vals;
unordered_map<Key, Vec, Hash> saved;

void expand(unsigned w, unsigned pre, unsigned suf, int shift, int sign,
            Four &out) {
  if (w < 16) {
    U comb = pre | ((w | (suf << 4)) << shift);
    for (int i = 0; i < rows; ++i)
      for (int j = 0; j < 4; ++j)
        out[j][i] += sign * int(mix(comb + ((4ULL * i + 1 + j) << 32)) % p);
    return;
  }
  unsigned a = w & 15;
  expand(w >> 4, pre | (a << shift), suf, shift + 4, sign, out);
  expand(w >> 4, pre, (suf << 4) | a, shift, -sign, out);
}
const Four &value(unsigned w) {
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
      int start = k + min(k, second) + min(k, third) + min(k, 1);
      int size = 1 + (k < second) + (k < third) + (k == 0);
      const Four *c[4], *ca[4];
      for (int q = 0; q < size; q++) {
        unsigned x = key.w[start + q];
        c[q] = &value(x);
        ca[q] = &value((x << 4) | key.w[7]);
      }
      auto determinant = [&](int h, int change) {
        const auto &a = (change == 0 ? *ca[0] : *c[0]);
        if (size == 1)
          return a[0][h];
        const auto &b = (change == 1 ? *ca[1] : *c[1]);
        if (size == 2)
          return md(a[0][h] * b[1][h] - a[1][h] * b[0][h]);
        const auto &l = (change == 2 ? *ca[2] : *c[2]);
        if (size == 4) {
          auto &d = (change == 3 ? *ca[3] : *c[3]);
          int ans = 0;
          for (int i = 0; i < 4; i++) {
            int j = (i + 1) % 4, k = (i + 2) % 4, m = (i + 3) % 4;
            int det =
                md(1LL * b[j][h] * (l[k][h] * d[m][h] - l[m][h] * d[k][h]) +
                   1LL * b[k][h] * (l[m][h] * d[j][h] - l[j][h] * d[m][h]) +
                   1LL * b[m][h] * (l[j][h] * d[k][h] - l[k][h] * d[j][h]));
            ans += (i % 2 ? -1 : 1) * a[i][h] * det;
          }
          return md(ans);
        }
        long long v = 0;
        for (int i = 0; i < 3; i++)
          v += 1LL * a[i][h] *
               (b[(i + 1) % 3][h] * l[(i + 2) % 3][h] -
                b[(i + 2) % 3][h] * l[(i + 1) % 3][h]);
        return md(v);
      };
      for (int i = 0; i < rows; i++) {
        int u = determinant(i, -1), v = 0;
        for (int q = 0; q < size; q++)
          v += determinant(i, q);
        d[i] = md(d[i] * u + z[i] * v);
        z[i] = md(z[i] * u);
      }
    }
    it->second = d;
  }
  return it->second;
}
struct Plan {
  array<int, 10> pos;
  vector<int> len;
  void use(const array<int, 10> &lab, int sign, Count &out) {
    Key key;
    key.w[7] = lab[pos[0]];
    int q = 1;
    for (int i = 0; i < n; ++i) {
      auto &x = key.w[i];
      int k = len[i];
      for (int j = 0; j < k; ++j)
        x |= lab[pos[q++]] << (4 * j);
      if (k > 1) {
        int a = (x >> (4 * k - 8)) & 15, b = x >> (4 * k - 4);
        if (a == b)
          return;
        if (a > b) {
          x ^= ((a ^ b) * 17) << (4 * k - 8);
          sign = -sign;
        }
      }
    }
    for (int k = 0; k < first; k++) {
      int j = k + min(k, second) + min(k, third) + min(k, 1),
          size = 1 + (k < second) + (k < third) + (k == 0);
      for (int r = 0; r < size; r++)
        for (int s = r + 1; s < size; s++) {
          if (key.w[j + r] == key.w[j + s])
            return;
          if (key.w[j + r] > key.w[j + s]) {
            swap(key.w[j + r], key.w[j + s]);
            sign = -sign;
          }
        }
      for (int r = j; r >= size; r -= size) {
        if (r == 4 || r == 3 * third + 1 || r == 2 * second + third + 1)
          break;
        auto f = key.w.begin() + r;
        if (!lexicographical_compare(f, f + size, f - size, f))
          break;
        swap_ranges(f, f + size, f - size);
      }
    }
    out[key] += sign;
  }
};
struct Young {
  vector<pair<int, int>> blocks;
  array<int, 10> lab;
  Young(string s) {
    int b = 0;
    for (int j = 0; j < 10; ++j) {
      int h = 0;
      for (char ch : s)
        if ((ch == 'a' ? 10 : ch - '0') > j)
          lab[b + h] = h + 1, ++h;
      if (h > 1)
        blocks.push_back({b, h});
      b += h;
    }
    assert(b == totalN);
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
  int total, target, cases = 0, columns = 0;

  while (cin >> first >> second >> third >> totalN >> shape >> total >>
         target) {
    n = first + second + third + 1;
    assert(n == 6 && totalN == 9 && third == 1 && total == target &&
           target > 0);
    ++cases;
    columns += target;
    rows = target + 5;
    assert(rows <= limit);
    Young y(shape);
    vals.clear();
    saved.clear();
    vector<Vec> piv(rows);

    for (int index = 0; index < target; index++) {
      Plan a;
      a.len.assign(n, 1);
      {
        string s;
        cin >> s;
        assert(s.size() == n + 11 && s[n] == '/');
        for (int j = 0; j < n; ++j)
          a.len[j] = s[j] - '0';
        for (int j = 0; j < 10; ++j)
          a.pos[j] = s[n + 1 + j] - '0';
        for (int j = totalN; j < 10; j++)
          assert(a.pos[j] == j);
        auto b = a.pos;
        sort(b.begin(), b.end());
        for (int j = 0; j < 10; ++j)
          assert(b[j] == j);
        assert(*min_element(a.len.begin(), a.len.end()) >= 1 &&
               accumulate(a.len.begin(), a.len.end(), 0) == totalN - 1);
      }
      bool pivot = false;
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
            pivot = true;
            break;
          }
        }
      if (saved.size() > 30000)
        saved.clear();
      if (!pivot)
        return 1;
    }
  }
  cout << "four-row action " << cases << " types " << columns
       << " independent columns" << endl;
}
