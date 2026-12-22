#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <unordered_map>
#ifdef NDEBUG
#error Assertions required
#endif
#include <string>
#include <vector>
using namespace std;
constexpr int p = 1009, M = 450;
using U = uint64_t;
int L, r, mask;
int rows, n;
using V = array<int, M>;
int md(long long z) {
  int r = z % p;
  return r < 0 ? r + p : r;
}
int inv(int x) {
  int z = 1;
  for (int i = p - 2; i; i >>= 1, x = x * x % p)
    if (i & 1)
      z = z * x % p;
  return z;
}
unsigned long long mix(unsigned long long a) {
  a ^= a >> 29;
  a *= 0xbf58476d1ce4e5b9ULL;
  a ^= a >> 31;
  a *= 0x94d049bb133111ebULL;
  return a ^ (a >> 29);
}
// A word in successive hexadecimal digits denotes a right-nested bracket.
int weight(U w, int k, int h) {
  if (mask && w > 2 && w < 16)
    return 0;
  return mix(w + (uint64_t(3 * h + k + 1) << 40)) % p;
}
using A = array<V, 2>;
unordered_map<U, A> vals;
void expand(U a, U left, U right, int shift, int sign, A &v) {
  if (a < 16) {
    U w = left | ((a | (right << 4)) << shift);
    for (int k = 0; k < 2; k++)
      for (int h = 0; h < rows; h++)
        v[k][h] += sign * weight(w, k, h);
    return;
  }
  U x = a & 15;
  expand(a >> 4, left | (x << shift), right, shift + 4, sign, v);
  expand(a >> 4, left, (right << 4) | x, shift, -sign, v);
}
const A &val(U w) {
  auto [it, fresh] = vals.try_emplace(w);
  if (fresh) {
    expand(w, 0, 0, 0, 1, it->second);
    for (auto &v : it->second)
      for (int h = 0; h < rows; h++)
        v[h] = md(v[h]);
  }
  return it->second;
}

using K = array<U, 16>;
struct Hash {
  template <class T> size_t operator()(const T &q) const {
    U a = 0;
    for (auto b : q)
      a = 131 * a + b;
    return mix(a);
  }
};
using Pair = array<U, 2>;
unordered_map<Pair, V, Hash> bv;
unordered_map<K, V, Hash> cachev;
int size4(U w) { return (67 - __builtin_clzll(w)) / 4; }
// Expand [x,y] as the associative expansion of x acting on y by adjoints.
const V &bracket(U x, U y) {
  auto [it, fresh] = bv.try_emplace(Pair{x, y});
  if (!fresh)
    return it->second;
  auto &v = it->second;
  if (x == y)
    return v;
  int s = 1;
  if (x > y)
    swap(x, y), s = -1;
  int k = size4(x);
  assert(k + size4(y) <= 8);
  auto rec = [&](auto &&self, U w, U left, U right, int sh, int sign) -> void {
    if (w < 16) {
      U longword = left | ((w | (right << 4)) << sh) | (y << (4 * k));
      auto &t = val(longword);
      for (int h = 0; h < rows; h++)
        v[h] += sign * (t[1][h] - t[0][h]);
    } else {
      U a = w & 15;
      self(self, w >> 4, left | (a << sh), right, sh + 4, sign);
      self(self, w >> 4, left, (right << 4) | a, sh, -sign);
    }
  };
  rec(rec, x, 0, 0, 0, s);
  for (int h = 0; h < rows; h++)
    v[h] = md(v[h]);
  return v;
}
// Remove one entry in either row and bracket it into an opposite-row slot.
const V &evaluate(const K &w) {
  auto [it, fresh] = cachev.try_emplace(w);
  if (!fresh)
    return it->second;
  auto &out = it->second;
  int first = r - L;
  int a = -1, b = -1;
  for (int i = 0; i < r; i++)
    if (mask && w[i] > 2 && w[i] < 16) {
      int &pos = i < first ? a : b;
      if (pos >= 0)
        return out;
      pos = i;
    }
  for (int i = 0; i < first; i++) {
    if (a >= 0 && a != i)
      continue;
    if (i && w[i] == w[i - 1])
      continue;
    for (int j = first; j < r; j++) {
      if (b >= 0 && b != j)
        continue;
      if (j > first && w[j] == w[j - 1])
        continue;
      if (w[i] == w[j])
        continue;
      int m = count(w.begin(), w.begin() + first, w[i]) *
              count(w.begin() + first, w.begin() + r, w[j]);
      V v = bracket(w[i], w[j]);
      for (int k = 0; k < r; k++) {
        if (k == i || k == j)
          continue;
        auto &u = val(w[k])[k >= first];
        for (int h = 0; h < rows; h++)
          v[h] = (v[h] * u[h]) % p;
      }
      for (int h = 0; h < rows; h++)
        out[h] += m * v[h];
    }
  }
  for (int h = 0; h < rows; h++)
    out[h] %= p;
  return out;
}
struct Test {

  array<int, 22> sgl{};
  int nsgl = 0;
  array<int, 22> idx{}, wordlen{}, groups{}, labels{};
  int cnt;
  vector<int> block;
  unordered_map<K, int, Hash> terms;
  Test(string shape) {
    cnt = 0;
    for (int i = 0; i < n; i++) {
      int h = 0;
      for (char c : shape)
        if ((c >= 'a' ? c - 'a' + 10 : c - '0') > i)
          h++;
      if (!h)
        break;
      block.push_back(h);
      cnt += h;
    }
    assert(cnt == n && shape.size() <= 8);
  }
  void read(string s) {

    assert(int(s.size()) == r + n + 1 && s[r] == '/');
    for (int i = 0; i < r; i++) {
      wordlen[i] = s[i] - '0';
      assert(wordlen[i] >= 1 && wordlen[i] <= 7);
    }
    assert(accumulate(wordlen.begin(), wordlen.begin() + r, 0) == n);
    for (int i = 0; i < n; i++)
      idx[i] =
          s[r + 1 + i] >= 'a' ? s[r + 1 + i] - 'a' + 10 : s[r + 1 + i] - '0';
    auto v = idx;
    sort(v.begin(), v.begin() + n);
    for (int i = 0; i < n; i++)
      assert(v[i] == i);
  }
  void take(int sign) {
    K w{};
    int k = 0;

    for (int i = 0; i < r; i++) {
      int d = wordlen[i];
      U v = 0;
      for (int j = 0; j < d; j++)
        v |= U(labels[idx[k++]]) << (4 * j);
      if (d > 1) {
        int b = (v >> (4 * d - 8)) & 15, c = v >> (4 * d - 4);
        if (b == c)
          return;
        if (b > c)
          v ^= (U(b ^ c) * 17) << (4 * d - 8), sign = -sign;
      }
      w[i] = v;
    }

    int nbad = 0;
    for (int h = 0; h < r; h++)
      if (mask && w[h] > 2 && w[h] < 16 && ++nbad > 2)
        return;
    for (int u = 0; u < (1 << L); u++) {
      K v{};
      for (int j = 0; j < L; j++) {
        v[j] = w[2 * j + ((u >> j) & 1)];
        v[r - L + j] = w[2 * j + 1 - ((u >> j) & 1)];
      }
      for (int j = L; j < r - L; j++)
        v[j] = w[j + L];
      sort(v.begin(), v.begin() + r - L);
      sort(v.begin() + r - L, v.begin() + r);

      bool high1 = false, high2 = false, ok = true;
      for (int i = 0; i < r; i++)
        if (mask && v[i] > 2 && v[i] < 16) {
          auto &x = i < r - L ? high1 : high2;
          if (x) {
            ok = false;
            break;
          }
          x = true;
        }
      if (!ok)
        continue;
      terms[v] += __builtin_parity(u) ? -sign : sign;
    }
  }
  void rec(int id, int offset, int sign) {
    if (id == int(block.size())) {
      take(sign);
      return;
    }
    int h = block[id];
    auto walk = [&](auto &&self, int m, int mask, int s) -> void {
      if (m == h) {
        rec(id + 1, offset + h, s);
        return;
      }
      int i = offset + m;
      for (int b = 1; b <= h; b++) {
        if (mask & (1 << b))
          continue;
        bool ok = true;
        for (int k = 0; k < i; ++k)
          if (groups[k] == groups[i] && groups[i] != -1) {
            if (labels[k] == b || (k >= offset && labels[k] > b)) {
              ok = false;
              break;
            }
          }
        if (!ok)
          continue;
        int add = ::mask && sgl[i] && b > 2;
        if (nsgl + add > 2)
          continue;
        nsgl += add;
        labels[i] = b;
        self(self, m + 1, mask | (1 << b),
             __builtin_parity(mask >> (b + 1)) ? -s : s);
        nsgl -= add;
      }
    };
    walk(walk, 0, 0, sign);
  }
  V run() {
    terms.clear();
    groups.fill(-1);
    int k = 0;
    sgl.fill(0);
    for (int i = 0; i < r; i++) {
      if (wordlen[i] == 1)
        sgl[idx[k]] = 1;
      if (wordlen[i] == 1 && i < 2 * L)
        groups[idx[k]] = i / 2;
      if (wordlen[i] > 1)
        groups[idx[k + wordlen[i] - 1]] = groups[idx[k + wordlen[i] - 2]] =
            i + 6;
      k += wordlen[i];
    }
    rec(0, 0, 1);
    V v{};
    for (auto &[x, m] : terms)
      if (m) {
        auto &u = evaluate(x);
        for (int j = 0; j < rows; j++)
          v[j] = md(v[j] + 1LL * m * u[j]);
      }
    return v;
  }
};

int main() {
  string name;
  int m;
  while (cin >> mask >> r >> L >> n >> name >> m) {
    assert((mask == 0 || mask == 1) &&
           ((r == 14 && L == 4) || (r == 16 && L == 2)));
    assert((n == 19 || n == 20) && m > 0 && m + 3 <= M);
    rows = m + 3;
    cachev.clear();
    vals.clear();
    bv.clear();
    Test t(name);
    vector<V> piv(rows);
    for (int j = 0; j < m; j++) {
      string s;
      assert(cin >> s);
      t.read(s);
      auto v = t.run();
      bool ok = false;
      for (int i = 0; i < rows; i++)
        if (v[i]) {
          if (piv[i][i]) {
            int x = v[i];
            for (int h = i; h < rows; h++)
              v[h] = md(v[h] - x * piv[i][h]);
          } else {
            int x = inv(v[i]);
            for (int h = i; h < rows; h++)
              piv[i][h] = md(x * v[h]);
            ok = true;
            break;
          }
        }
      assert(ok);
      if (vals.size() > 3500)
        vals.clear();
      if (cachev.size() > 8000)
        cachev.clear();
      if (bv.size() > 3600)
        bv.clear();
    }
    cout << r - L << " " << L << " " << name << " " << m << endl;
  }
  assert(cin.eof());
}
