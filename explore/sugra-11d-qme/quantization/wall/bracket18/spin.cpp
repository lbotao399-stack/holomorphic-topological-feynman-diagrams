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
int q, nrows, kmax;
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
int nspin, nu;
bool six;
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
constexpr int rows = 7;
// Each active word fixes a cyclic order. Insert all passive entries.
unordered_map<U, Test> tracecache;
unordered_map<U, Matt> memo;
U inputkey(U active, U passive) { return active * 268435456 + passive; }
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
    U active = w >> 28, passive = w & 268435455;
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
    bool marked[18] = {};
    int p = 0;
    if (!nspin)
      for (int u : a.len) {
        int d = u % 10, r = u / 10;
        for (int j = 0; j < d + r; j++)
          marked[a.p[p++]] = d && j < d + 2;
      }
    int b = base[i], h = heights[i];
    auto go = [&](auto &&self, int k, int z) -> void {
      if (!nspin && k && lab[b + k - 1] > 3 && !marked[b + k - 1])
        return;
      if (k + 1 == h) {
        if (!nspin && lab[b + k] > 3 && !marked[b + k])
          return;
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
using Det = unordered_map<U, int>;
vector<Det> poly;
U pos(int x, int y) { return 1ULL << (4 * (3 * x + y)); }
// Coefficients of det^4 times one fourth power or two squares, with contraction
// factorials.
void polyinit() {
  poly.clear();
  poly.resize(nu);
  for (int h = 0; h < nu; h++) {
    Det d{{0, 1}};
    for (int i = 0; i < 8; i++) {
      Det g;
      for (auto [k, c] : d) {
        if (i < 4) {
          int a[3] = {0, 1, 2};
          do {
            int sign =
                ((a[0] > a[1]) + (a[0] > a[2]) + (a[1] > a[2])) % 2 ? -1 : 1;
            auto w = k + pos(0, a[0]) + pos(1, a[1]) + pos(2, a[2]);
            g[w] = mod(g[w] + c * sign);
          } while (next_permutation(a, a + 3));
        } else
          for (int j = 0; j < 3; j++) {
            auto w = k + pos(six && i >= 6, j);
            g[w] = mod(g[w] + c * int(mix(65537ULL * h + 6789 + j) % prime));
          }
      }
      d.swap(g);
    }
    for (auto &[k, c] : d)
      for (U t = k; t; t >>= 4)
        for (int j = int(t & 15); j > 1; j--)
          c = mod(c * j);
    poly[h] = d;
  }
}
struct Act {
  int l = 0;
  U a[5] = {};
};
struct Slot {
  U z;
  int block;
};
void finish(Act *A, U bases, int scale, Row &out) {
  Slot extra[3];
  int n = 0;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < A[i].l; j++) {
      auto z = A[i].a[j];
      if (z <= 3)
        bases += pos(i, int(z) - 1);
      else {
        if (z <= rows)
          return;
        assert(n < 3);
        extra[n++] = {z, i};
      }
    }
  for (int t = 0; t < nu; t++) {
    auto rec = [&](auto &&self, int i, U w, int v) -> int {
      if (i == n) {
        auto it = poly[t].find(w);
        return it == poly[t].end() ? 0 : it->second * v;
      }
      auto [z, b] = extra[i];
      int s = 0;
      for (int j = 0; j < 3; j++)
        s +=
            self(self, i + 1, w + pos(b, j),
                 mod(v * int(mix(z + 123451ULL * j + t * 1993999ULL) % prime)));
      return s;
    };
    out[t] = mod(out[t] + rec(rec, 0, bases, scale));
  }
}
// Transpose a sequence of bracket substitutions on the three cycles.
void merge(Act *A, U bases, int scale, int d, Row &out) {
  if (!d) {
    finish(A, bases, scale, out);
    return;
  }
  for (int i = 0; i < 3; i++) {
    auto saved = A[i];
    if (saved.l < 3)
      continue;
    for (int j = 0; j < saved.l; j++) {
      U a = saved.a[j], b = saved.a[(j + 1) % saved.l];
      if (a == b)
        continue;
      A[i].l = saved.l - 1;
      A[i].a[0] =
          8 + (mix(min(a, b) + max(a, b) * 3472391ULL + d * 1198117ULL) >> 1);
      for (int k = 1; k < A[i].l; k++)
        A[i].a[k] = saved.a[(j + k + 1) % saved.l];
      merge(A, bases, a > b ? mod(-scale) : scale, d - 1, out);
    }
    A[i] = saved;
  }
}
unordered_map<Key, Row, Hash> joined;
const Row &contribution(Key k) {
  auto [it, fresh] = joined.try_emplace(k);
  if (!fresh)
    return it->second;
  Act A[3];
  U bases = 0;
  int scale = 1, b = six ? 0 : 1;
  for (int i = 0; i < 3; i++) {
    U y = k[i] >> 28;
    int l = 0;
    for (U z = k[i] & 268435455; z; z >>= 4)
      l += z & 15;
    int r = l + (y ? 2 : 0);
    int p = six ? (r == 4 ? 2 : b++) : (r == 8 ? 0 : b++);
    assert((r == (six ? 6 : 8) || r == 4) && p < 3);
    if (k[i] & 0xffff000ULL)
      return it->second;
    bases += (k[i] & 4095) << (12 * p);
    if (y) {
      // Either orientation of the last pair gives the same bracket test.
      scale *= 2;
      while (y) {
        A[p].a[A[p].l++] = y & 7;
        y >>= 3;
      }
      reverse(A[p].a, A[p].a + A[p].l);
    } else
      scale *= 2 * r; // All dihedral representatives of a passive cycle.
  }
  assert(b == (six ? 2 : 3));
  merge(A, bases, scale, q - 16, it->second);
  return it->second;
}

bool column(Shape &sh, const Plan &plan, Row *piv) {
  bool extra = plan.len.size() == 3 && plan.len[0] / 10 == (six ? 6 : 8) &&
               plan.len[1] / 10 == (six ? 6 : 4) && plan.len[2] / 10 == 4;
  Terms t;
  sh.walk(plan, 0, 1, t);
  Row u{};
  for (auto &[k, z] : t)
    if (z) {
      if (extra && nu) {
        const auto &y = contribution(k);
        for (int j = 0; j < nu; j++)
          u[nspin + j] = mod(u[nspin + j] + 1LL * z * y[j]);
      }
      if (!nspin)
        continue;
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
  for (int j = 0; j < nrows; j++)
    if (u[j]) {
      if (piv[j][j]) {
        int v = u[j];
        for (int i = j; i < nrows; ++i)
          u[i] = mod(u[i] - v * piv[j][i]);
      } else {
        int v = inv(u[j]);
        for (int i = j; i < nrows; ++i)
          piv[j][i] = mod(u[i] * v);
        return true;
      }
    }
  return false;
}

int main() {
  prep();
  string mode, s;
  int a, b, m;
  while (cin >> mode >> s >> a >> b >> m) {
    q = 0;
    for (char x : s)
      q += digit(x);
    kmax = q - 17;
    assert(kmax == 1);
    six = mode == "six";
    assert(mode == "top" || mode == "joint" || six);
    int top = mode == "top";
    nspin = a ? a + (top ? 3 : 1) : 0;
    nu = b + (b ? 2 : 0);
    nrows = nspin + nu;
    assert(nrows <= N && m <= a + b && m > 0);
    polyinit();
    joined.clear();
    tracecache.clear();
    Shape sh(s);
    Row piv[N]{};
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
      if (top)
        assert(d == 18);
      else if (d != 18) {
        assert(
            (profile == (six ? vector<int>{6, 6, 4} : vector<int>{8, 4, 4})) ||
            (profile == vector<int>{10, 6}) || (profile == vector<int>{8, 8}));
      }
      for (j++; j < rec.size(); j++)
        test.p.push_back(digit(rec[j]));
      auto order = test.p;
      assert(order.size() == q);
      sort(order.begin(), order.end());
      for (int k = 0; k < q; k++)
        assert(order[k] == k);
      assert(column(sh, test, piv));
    }
    cout << mode << " " << s << " rank " << m << endl;
  }
  assert(cin.eof());
}
