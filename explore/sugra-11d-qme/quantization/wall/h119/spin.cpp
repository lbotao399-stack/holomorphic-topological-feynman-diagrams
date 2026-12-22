#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
#include <cassert>
#include <string>
#include <unordered_map>

#include <iostream>
#include <numeric>
using namespace std;
using U = uint64_t;
constexpr int prime = 1009, N = 24, D = 6;
int mod(long long a) {
  int r = a % prime;
  return r < 0 ? r + prime : r;
}
int inv(int a) {
  int z = 1;
  for (int k = prime - 2; k; k /= 2, a = mod(a * a))
    if (k & 1)
      z = mod(z * a);
  return z;
}
int digit(char a) { return a <= '9' ? a - '0' : a - 'a' + 10; }

U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 29;
  return x;
}
constexpr int q = 19, kmax = 2;
struct Matt {
  int a[3][D][D] = {};
};
struct Jet {
  int x[3] = {};
  void mul(Jet b) {
    int v = x[0] * b.x[2] + x[1] * b.x[1] + x[2] * b.x[0];
    x[1] = mod(x[0] * b.x[1] + x[1] * b.x[0]);
    x[0] = mod(x[0] * b.x[0]);
    x[2] = mod(v);
  }
};
using Row = array<int, N>;
using Test = array<Jet, N>;
int nspin;
int A[N][10][D][D];
void prep() {
  for (int r = 0; r < N; r++)
    for (int s = 0; s < 10; s++)
      for (int i = 0; i < D; i++)
        for (int j = 0; j < D; j++) {
          int k = j ^ 1;
          A[r][s][i][j] =
              (j % 2 ? 1 : -1) * int(mix(1234567ULL * r + 10000 * s +
                                         100 * min(i, k) + max(i, k) + 77) %
                                     prime);
        }
}
constexpr int rows = 6;
// Each active word fixes a cyclic order. Insert all passive entries.
unordered_map<U, Test> tracecache;
unordered_map<U, Matt> memo;
U inputkey(U active, U passive) { return active * 16777216 + passive; }
Matt dyn(int r, U active, U passive) {
  auto key = inputkey(active, passive);
  auto it = memo.find(key);
  if (it != memo.end())
    return it->second;
  Matt out;
  if (!active && !passive) {
    for (int j = 0; j < D; j++)
      out.a[0][j][j] = 1;
    return out;
  }
  auto append = [&](Matt m, int b, int k0) {
    for (int k = 0; k <= kmax; k++)
      for (int j = 0; j < D; ++j) {
        int shift = k - int(j >= 2);
        if (shift < 0)
          continue;
        for (int i = 0; i < D; ++i) {
          int u = 0;
          for (int t = 0; t < D; t++)
            u += m.a[shift][i][t] * A[r][b][t][j];
          out.a[k][i][j] = mod(out.a[k][i][j] + k0 * mod(u));
        }
      }
  };
  if (active)
    append(dyn(r, active >> 3, passive), active & 7, 1);
  for (int b = 0; b < rows; b++)
    if (int k = (passive >> (4 * b)) & 15)
      append(dyn(r, active, passive - (1ULL << (4 * b))), b + 1, k);
  return memo[key] = out;
}
const Test &trace(U w) {
  auto [it, fresh] = tracecache.try_emplace(w);
  if (fresh) {
    U active = w >> 24, passive = w & 16777215;
    for (int r = 0; r < nspin; r++) {
      memo.clear();
      Matt m = dyn(r, active >> 3, passive);
      for (int k = 0; k <= kmax; k++) {
        int u = 0;
        if (active) {
          for (int i = 0; i < D; i++)
            if (k >= int(i >= 2))
              for (int j = 0; j < D; j++)
                u += m.a[k - int(i >= 2)][i][j] * A[r][active & 7][j][i];
        } else
          for (int i = 0; i < D; i++)
            u += m.a[k][i][i];
        it->second[r].x[k] = mod(u);
      }
    }
  }
  return it->second;
}
struct Plan {
  vector<int> p, len;
};
using Key = array<U, 10>;
struct Hash {
  size_t operator()(const Key &k) const {
    U u = 0;
    for (auto x : k)
      u = 7919 * u + x;
    return mix(u);
  }
};
using Terms = unordered_map<Key, int, Hash>;
struct Shape {
  vector<int> heights, base, lab;
  Shape(string s) {
    for (int j = 0; j < digit(s[0]); j++) {
      int h = 0;
      base.push_back(lab.size());
      for (char a : s)
        if (digit(a) > j)
          lab.push_back(++h);
      assert(h <= rows);
      heights.push_back(h);
    }
    assert(lab.size() == q);
  }
  void emit(const Plan &a, int sign, Terms &out) {
    Key k{};
    int u = 0, z = 0;
    for (int code : a.len) {
      int r = code / 10, f = code % 10;
      int active = f ? 2 + f : 0;
      int n = r + f;
      U act = 0, pas = 0, rev = 0;
      for (int i = 0; i < active; ++i) {
        int t = lab[a.p[z++]];
        act = act * 8 + t;
        rev += U(t) << (3 * i);
      }
      if (active) {
        U y = act, t = rev;
        for (int i = 1; i < active; ++i) {
          y = (y >> 3) | ((y & 7) << (3 * active - 3));
          act = min(act, y);
          t = (t >> 3) | ((t & 7) << (3 * active - 3));
          rev = min(rev, t);
        }
        if (f % 2 && act == rev)
          return;
        if (f % 2 && act > rev)
          sign = -sign;
        act = min(act, rev);
      }
      for (int i = active; i < n; i++) {
        int t = lab[a.p[z++]];
        assert(t <= rows);
        pas += 1ULL << (4 * t - 4);
      }
      k[u++] = inputkey(act, pas);
    }
    sort(k.begin(), k.begin() + u);
    out[k] += sign;
  }
  void walk(const Plan &a, int i, int sign, Terms &out) {
    if (i == heights.size() || heights[i] == 1) {
      emit(a, sign, out);
      return;
    }
    int b = base[i], h = heights[i];
    auto go = [&](auto &&self, int k, int z) -> void {
      if (k + 1 == h) {
        walk(a, i + 1, z, out);
        return;
      }
      for (int j = k; j < h; ++j) {
        swap(lab[b + k], lab[b + j]);
        self(self, k + 1, j == k ? z : -z);
        swap(lab[b + k], lab[b + j]);
      }
    };
    go(go, 0, sign);
  }
};
struct Act {
  int n = 0;
  U v[5]{};
};
U pos(int x, int y) { return 1ULL << (4 * (3 * x + y)); }
unordered_map<U, int> sq;
// The square of the 3 by 3 determinant, with coordinate factorials.
void initialize() {
  int a[3] = {0, 1, 2};
  auto parity = [](int *p) {
    return ((p[0] > p[1]) + (p[0] > p[2]) + (p[1] > p[2])) % 2 ? -1 : 1;
  };
  do {
    int b[3] = {0, 1, 2};
    do {
      U w = 0;
      for (int j = 0; j < 3; j++)
        w += pos(j, a[j]) + pos(j, b[j]);
      sq[w] += parity(a) * parity(b);
    } while (next_permutation(b, b + 3));
  } while (next_permutation(a, a + 3));
  for (auto &[k, c] : sq)
    for (U t = k; t; t >>= 4)
      if ((t & 15) == 2)
        c *= 2;
}
int coord(U v, int seed) {
  return v == 1 ? 0 : mix(v + 87341ULL * seed + 141) % 3;
}
// One active triple remains. Test its determinant. In each passive
// group, add the required power of the first coordinate to det^2.
void finish(const Act *A, const U *pass, const int *r, int f,
            array<int, 2> &out) {
  int pick = -1;
  for (int i = 0; i < 3; i++)
    if (A[i].n == 3)
      pick = i;
  assert(pick >= 0);
  for (int t = 0; t < 24; t++) {
    int a[3], v = 1;
    for (int j = 0; j < 3; j++)
      a[j] = coord(A[pick].v[j], t);
    if ((a[0] == a[1]) || (a[0] == a[2]) || (a[1] == a[2]))
      continue;
    if (a[0] == (a[1] + 1) % 3)
      v = -1;
    U w = 0;
    bool ok = true;
    for (int i = 0; i < 3; i++) {
      int x[3] = {};
      for (int j = 0; j < 6; j++)
        x[coord(j + 1, t)] += int((pass[i] >> (4 * j)) & 15);
      if (i != pick)
        for (int j = 0; j < A[i].n; j++)
          x[coord(A[i].v[j], t)]++;
      if (x[1] + x[2] > 2) {
        ok = false;
        break;
      }
      for (int j = 0; j < 3; j++)
        w += pos(i, j) * (j ? x[j] : 2 - x[1] - x[2]);
      for (int j = 3 - x[1] - x[2]; j <= x[0]; j++)
        v = mod(v * j);
    }
    if (!ok)
      continue;
    auto it = sq.find(w);
    if (it != sq.end()) {
      auto &e = out[r[pick] == 8 ? 0 : 1];
      e = mod(e + 1LL * v * it->second * f * (t + 1));
    }
  }
}
// Transpose a Lie substitution by merging adjacent active labels.
void merge(Act *A, const U *pass, const int *r, int f, int d,
           array<int, 2> &out) {
  if (!d) {
    finish(A, pass, r, f, out);
    return;
  }
  for (int i = 0; i < 3; i++) {
    auto saved = A[i];
    if (saved.n < 3)
      continue;
    for (int j = 0; j < saved.n; j++) {
      U a = saved.v[j], b = saved.v[(j + 1) % saved.n];
      if (a == b)
        continue;
      A[i].n = saved.n - 1;
      A[i].v[0] =
          8 + (mix(min(a, b) + max(a, b) * 3472391ULL + d * 1198117ULL) >> 1);
      for (int k = 1; k < A[i].n; k++)
        A[i].v[k] = saved.v[(j + k + 1) % saved.n];
      merge(A, pass, r, a > b ? -f : f, d - 1, out);
    }
    A[i] = saved;
  }
}
unordered_map<Key, array<int, 2>, Hash> oddcache;
array<int, 2> contribution(Key k) {
  auto [it, fresh] = oddcache.try_emplace(k);
  if (!fresh)
    return it->second;
  Act A[3];
  U pass[3];
  int r[3];
  for (int i = 0; i < 3; i++) {
    U y = k[i] >> 24;
    pass[i] = k[i] & 16777215;
    r[i] = y ? 2 : 0;
    for (U z = pass[i]; z; z >>= 4)
      r[i] += z & 15;
    while (y) {
      A[i].v[A[i].n++] = y & 7;
      y >>= 3;
    }
    reverse(A[i].v, A[i].v + A[i].n);
  }
  merge(A, pass, r, 1, 2, it->second);
  return it->second;
}
bool top(Shape &sh, const Plan &plan, Row *piv) {
  Terms t;
  sh.walk(plan, 0, 1, t);
  Row u{};
  for (auto &[k, z] : t)
    if (z) {
      Test f{};
      for (int r = 0; r < nspin; r++)
        f[r].x[0] = 1;
      for (auto w : k) {
        if (!w)
          break;
        auto &v = trace(w);
        for (int i = 0; i < nspin; i++)
          f[i].mul(v[i]);
      }
      for (int r = 0; r < nspin; r++) {
        int v = 0;
        for (int i = 0; i <= kmax; ++i)
          v += int(mix(55432ULL * r + i + 901) % prime) * f[r].x[i];
        u[r] = mod(u[r] + 1LL * z * mod(v));
      }
    }
  for (int j = 0; j < nspin; j++)
    if (u[j]) {
      if (piv[j][j]) {
        int v = u[j];
        for (int i = j; i < nspin; ++i)
          u[i] = mod(u[i] - v * piv[j][i]);
      } else {
        int v = inv(u[j]);
        for (int i = j; i < nspin; ++i)
          piv[j][i] = mod(u[i] * v);
        return true;
      }
    }
  return false;
}
bool odd(Shape &sh, const Plan &plan, Row *piv) {
  Terms dict;
  sh.walk(plan, 0, 1, dict);
  int x = 0, y = 0;
  for (auto &[k, c] : dict)
    if (c) {
      auto w = contribution(k);
      x = mod(x + 1LL * c * w[0]);
      y = mod(y + 1LL * c * w[1]);
    }
  if (!x && !y)
    return false;
  if (!piv[0][0] && !piv[0][1]) {
    piv[0][0] = x;
    piv[0][1] = y;
  } else if (!mod(piv[0][0] * y - piv[0][1] * x))
    return false;
  cout << " (" << x << "," << y << ")";
  return true;
}
int main() {
  initialize();
  prep();
  string mode, name;
  int m;
  while (cin >> mode >> name >> m) {
    assert(mode == "top" || (mode == "odd" && m == 2));
    Shape sh(name);
    assert(m > 0 && m + 3 <= N);
    nspin = m + 3;
    Row piv[N]{};
    tracecache.clear();
    oddcache.clear();
    cout << mode << " " << name;
    for (int i = 0; i < m; i++) {
      Plan test;
      string rec;
      assert(cin >> rec);
      int j = 0, d = 0, n = 0;
      vector<int> profile;
      for (; j + 1 < rec.size() && rec[j] != '/'; j += 2) {
        int r = digit(rec[j]), f = digit(rec[j + 1]);
        assert(2 <= r && r <= 10 && r % 2 == 0 && 0 <= f && f <= 3);
        profile.push_back(r);
        d += r;
        n += r + f;
        test.len.push_back(10 * r + f);
      }
      assert(n == q && j < rec.size() && rec[j] == '/');
      if (mode == "top")
        assert(d == 18);
      else
        assert((profile == vector<int>{8, 4, 4}));
      for (++j; j < rec.size(); j++)
        test.p.push_back(digit(rec[j]));
      auto order = test.p;
      assert(order.size() == q);
      sort(order.begin(), order.end());
      for (int k = 0; k < q; k++)
        assert(order[k] == k);
      assert(mode == "top" ? top(sh, test, piv) : odd(sh, test, piv));
    }
    cout << " rank " << m << endl;
  }
  assert(cin.eof());
}
