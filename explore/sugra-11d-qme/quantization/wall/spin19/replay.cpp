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
constexpr int prime = 1009, N = 75, D = 6;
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
int nrows;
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
int nspin, nu, nd, signature;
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
constexpr int rows = 8;
int keep;
// Each active word fixes a cyclic order. Insert all passive entries.
unordered_map<U, Test> tracecache;
unordered_map<U, Matt> memo;
U inputkey(U active, U passive) { return (active << 32) + passive; }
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
    append(dyn(r, active >> 4, passive), active & 15, 1);
  for (int b = 0; b < rows; b++)
    if (int k = (passive >> (4 * b)) & 15)
      append(dyn(r, active, passive - (1ULL << (4 * b))), b + 1, k);
  return memo[key] = out;
}
const Test &trace(U w) {
  auto [it, fresh] = tracecache.try_emplace(w);
  if (fresh) {
    U active = w >> 32, passive = uint32_t(w);
    for (int r = 0; r < nspin; r++) {
      memo.clear();
      Matt m = dyn(r, active >> 4, passive);
      for (int k = 0; k <= kmax; k++) {
        int u = 0;
        if (active) {
          for (int i = 0; i < D; i++)
            if (k >= int(i >= 2))
              for (int j = 0; j < D; j++)
                u += m.a[k - int(i >= 2)][i][j] * A[r][active & 15][j][i];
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
      int active = f ? min(r, keep) + f : 0;
      int n = r + f;
      U act = 0, pas = 0, rev = 0;
      for (int i = 0; i < active; ++i) {
        int t = lab[a.p[z++]];
        act = act * 16 + t;
        rev += U(t) << (4 * i);
      }
      if (active) {
        U y = act, t = rev;
        for (int i = 1; i < active; ++i) {
          y = (y >> 4) | ((y & 15) << (4 * active - 4));
          act = min(act, y);
          t = (t >> 4) | ((t & 15) << (4 * active - 4));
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
    bool marked[19] = {};
    int p = 0;
    if (!nspin)
      for (int u : a.len) {
        int d = u % 10, r = u / 10;
        for (int j = 0; j < d + r; j++)
          marked[a.p[p++]] = d && j < d + min(r, keep);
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
  U a[6] = {};
};
struct Slot {
  U z;
  int block;
};

void diagonal(Act *A, U bases, int scale, Row &out) {
  int count[3][2] = {};
  Slot extra[3];
  int n = 0;
  for (int i = 0; i < 3; i++) {
    count[i][0] = (bases >> (12 * i)) & 15;
    count[i][1] = (bases >> (12 * i + 4)) & 15;
    if ((bases >> (12 * i + 8)) & 15)
      return;
    for (int j = 0; j < A[i].l; j++) {
      U z = A[i].a[j];
      if (z <= 2)
        count[i][z - 1]++;
      else if (z <= rows)
        return;
      else {
        assert(n < 3);
        extra[n++] = {z, i};
      }
    }
  }
  // Polarize the two original rows. All terms omit a common 8! squared.
  constexpr int pf = 20160 * 20160;
  static int c88 = mod(2LL * pf * inv(128 * 70 * 70 % prime));
  static int c106 = mod(1LL * pf * inv(60 * 56 * 56 % prime));
  static int c664 = mod(-2LL * pf * inv(288 * 560 * 560 % prime));
  static int c844 = mod(-2LL * pf * inv(256 * 420 * 420 % prime));
  static int b844 = mod(-2 * 9450 * inv(70));
  for (int t = 0; t < nd; t++) {
    int v[3][11] = {};
    for (int i = 0; i < 3; i++) {
      int l = 0;
      v[i][0] = 1;
      auto mul = [&](U z) {
        int x = mix(z + t * 11543269ULL) % prime,
            y = mix(z + 1234567ULL + t * 11543269ULL) % prime;
        for (int j = ++l; j > 0; j--)
          v[i][j] = mod(v[i][j] * y + v[i][j - 1] * x);
        v[i][0] = mod(v[i][0] * y);
      };
      for (int j = 0; j < 2; j++)
        for (int k = 0; k < count[i][j]; k++)
          mul(j + 1);
      for (int k = 0; k < n; k++)
        if (extra[k].block == i)
          mul(extra[k].z);
    }
    auto x = v[0], y = v[1], z = v[2];
    long long u = 0;
    if (signature == 88)
      u = 32400LL * (x[8] * y[0] + x[0] * y[8]) + 1LL * c88 * x[4] * y[4];
    else if (signature == 106)
      u = 1LL * c106 * x[5] * y[3];
    else if (signature == 664)
      u = 1LL * c664 * x[3] * y[3] * z[2];
    else if (signature == 844)
      u = 1LL * b844 * x[8] * y[0] * z[0] + 1LL * b844 * x[0] * y[4] * z[4] +
          1LL * c844 * x[4] * y[2] * z[2];
    out[nu + t] = mod(out[nu + t] + scale * mod(u));
  }
}
void finish(Act *A, U bases, int scale, Row &out) {
  if (nd)
    diagonal(A, bases, scale, out);
  if (!nu || signature < 600)
    return;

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
    for (int i = 0; i < 3; i++)
      assert(!A[i].l || A[i].l == keep);
    finish(A, bases, scale, out);
    return;
  }
  for (int i = 0; i < 3; i++) {
    auto saved = A[i];
    if (saved.l <= keep)
      continue;
    for (int j = 0; j < saved.l; j++) {
      U a = saved.a[j], b = saved.a[(j + 1) % saved.l];
      if (a == b)
        continue;
      A[i].l = saved.l - 1;
      A[i].a[0] =
          9 + (mix(min(a, b) + max(a, b) * 3472391ULL + d * 1198117ULL) >> 1);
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
  int scale = 1, b = signature == 844 ? 1 : 0;
  int n = signature < 600 ? 2 : 3;
  for (int i = 0; i < n; i++) {
    U y = k[i] >> 32;
    int l = 0;
    for (U z = uint32_t(k[i]); z; z >>= 4)
      l += z & 15;
    int r = l + (y ? keep : 0);
    int p = signature == 88    ? b++
            : signature == 106 ? (r == 10 ? 0 : 1)
            : signature == 664 ? (r == 4 ? 2 : b++)
                               : (r == 8 ? 0 : b++);
    assert(p < n);
    assert((signature == 88 && r == 8) ||
           (signature == 106 && (r == 10 || r == 6)) ||
           (signature == 844 && (r == 8 || r == 4)) ||
           (signature == 664 && (r == 6 || r == 4)));
    if (k[i] & 0xfffff000ULL)
      return it->second;
    bases += (k[i] & 4095) << (12 * p);
    if (y) {
      // After all merges there remain keep active labels.
      if (keep == 2)
        scale *= 2;
      while (y) {
        A[p].a[A[p].l++] = y & 15;
        y >>= 4;
      }
      reverse(A[p].a, A[p].a + A[p].l);
    } else
      scale *= 2 * r; // All dihedral representatives of a passive cycle.
  }

  merge(A, bases, scale, q - 16, it->second);
  return it->second;
}

bool column(Shape &sh, const Plan &plan, Row *piv) {
  signature = 0;
  if (plan.len.size() <= 3)
    for (int code : plan.len)
      signature = signature * 10 + code / 10;
  const bool extra = signature == 106 || signature == 88 || signature == 664 ||
                     signature == 844;
  Terms t;
  sh.walk(plan, 0, 1, t);
  Row u{};
  for (auto &[k, z] : t)
    if (z) {
      if (extra && (nu || nd)) {
        const auto &y = contribution(k);
        for (int j = 0; j < nu + nd; j++)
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
        // The signed matching assigns one minus sign per cycle.
        u[r] = mod(u[r] + (plan.len.size() % 2 ? -1LL : 1LL) * z * mod(v));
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
  string name, mode;
  int a, b, c, m;
  while (cin >> mode >> keep >> name >> a >> b >> c >> m) {
    assert((mode == "six" || mode == "joint") && (keep == 2 || keep == 3));
    six = mode == "six";
    nspin = a ? a + 2 : 0;
    nu = b ? b + 1 : 0;
    nd = c ? c + 2 : 0;
    nrows = nspin + nu + nd;
    assert(m > 0 && m <= a + b + c && nrows <= N);
    polyinit();
    joined.clear();
    tracecache.clear();
    Shape sh(name);
    Row piv[N]{};
    for (int k = 0; k < m; k++) {
      string rec;
      assert(cin >> rec);
      Plan test;
      vector<int> lengths;
      int d = 0, x = 0, j = 0;
      for (; j + 1 < rec.size() && rec[j] != '/'; j += 2) {
        int r = digit(rec[j]), f = digit(rec[j + 1]);
        assert(2 <= r && r <= 10 && !(r % 2) && 0 <= f && f <= 3);
        lengths.push_back(r);
        d += r;
        x += r + f;
        test.len.push_back(10 * r + f);
      }
      assert(x == q && j < rec.size() && rec[j] == '/');
      if (d != 18)
        assert((lengths == vector<int>{8, 8}) ||
               (lengths == vector<int>{10, 6}) ||
               lengths == (six ? vector<int>{6, 6, 4} : vector<int>{8, 4, 4}));
      for (j++; j < rec.size(); j++)
        test.p.push_back(digit(rec[j]));
      auto z = test.p;
      sort(z.begin(), z.end());
      assert(z.size() == q);
      for (int i = 0; i < q; i++)
        assert(z[i] == i);
      assert(column(sh, test, piv));
      if (tracecache.size() > 100000)
        tracecache.clear();
      if (joined.size() > 160000)
        joined.clear();
    }
    cout << name << " rank " << m << endl;
  }
  assert(cin.eof());
}
