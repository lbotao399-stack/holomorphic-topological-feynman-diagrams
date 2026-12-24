// Ranks on the physical sign of six-spinor first-jet sections.
// The witness choices give lower bounds only. See six-global.md.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using I = int64_t;
using T = uint64_t;
#ifndef MOD
#define MOD 65537
#endif
constexpr I P = MOD;
#ifdef SEVEN
constexpr int N = 7;
#else
constexpr int N = 6;
#endif
using V = array<I, 4>;
using M = array<V, 4>;
using A = array<int, 6>;
using F = array<int, 12>;
using Mat = vector<vector<I>>;
mt19937 gen(2189);
I powm(I x, int n) {
  I y = 1;
  while (n) {
    if (n & 1)
      y = y * x % P;
    x = x * x % P;
    n >>= 1;
  }
  return y;
}
M product(const M &a, const M &b) {
  M u = {};
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++) {
      for (int k = 0; k < 4; k++)
        u[i][j] += a[i][k] * b[k][j];
      u[i][j] %= P;
    }
  return u;
}
M tr(const M &a) {
  M b;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      b[j][i] = a[i][j];
  return b;
}
M unit() {
  M v = {};
  for (int i = 0; i < 4; i++)
    v[i][i] = 1;
  return v;
}
pair<M, M> randomFrame() {
  M d = unit(), e = unit();
  for (int k = 0; k < 36; k++) {
    int i = gen() % 4, j = (i + 1 + gen() % 3) % 4;
    M g = unit(), h = unit();
    g[i][j] = gen() % P;
    h[i][j] = P - g[i][j];
    d = product(d, g);
    e = product(h, e);
  }
  return {d, e};
}
struct group {
  M g, h;
  A p;
  int s;
  bool operator<(const group &o) const { return p < o.p; }
};
M G[6];
vector<group> B;
F axis[6];
int eps(int a, int b) { return a == b ? 0 : ((b + 1) % 3 == a ? 1 : -1); }
T tag(int i) { return 1ULL << (4 * i); }
// For each subset of the six momentum axes, index its possible images.
struct stage {
  array<int, 720> perm;
  vector<int> idx;
  stage() = default;
  stage(int mask, int &off) {
    map<int, int> d;
    for (int j = 0; j < 720; j++) {
      int r = 0;
      for (int u = mask; u; u &= u - 1)
        r = r * 6 + B[j * 16].p[countr_zero((unsigned)u)];
      if (!d.count(r))
        d[r] = off++;
      perm[j] = d[r];
    }
    idx.assign(d.rbegin()->first + 1, -1);
    for (auto [r, v] : d)
      idx[r] = v;
  }
};
stage st[64];
int cnt[7];
vector<array<int, 12>> H;
vector<int> coeff;
unordered_map<T, vector<int>> powers;
unordered_map<T, vector<int>> memo;
const vector<int> &get(T key) {
  auto [it, b] = powers.try_emplace(key);
  // A recursive insertion can rehash the table. References remain valid.
  auto &v = it->second;
  if (b) {
    v.resize(11520);
    if (!key) {
      fill(v.begin(), v.end(), 1);
    } else {
      int j = countr_zero(key) / 4;
      auto &u = get(key - tag(j));
      for (int i = 0; i < 11520; i++)
        v[i] = I(u[i]) * H[i][j] % P;
    }
  }
  return v;
}
int deg(T r) {
  int n = 0;
  for (; r; r >>= 4)
    n += r & 15;
  return n;
}
// Signed sums over the rotation group, indexed by partial permutations.
// The 12 exponents (9 end entries, 3 contractions) use four bits each.
const vector<int> &sum(T key) {
  auto [it, b] = memo.try_emplace(key);
  if (!b)
    return it->second;
  int p = deg(key & ((1ULL << 36) - 1)) / 2, h = deg(key >> 36),
      k = min(9 - N, N - p - h);
  assert(k >= 0);
  T x = 0, y = 0, r = key;
  for (int i = 0; i < 4 && r; i++) {
    T q = tag(countr_zero(r) / 4);
    x += q;
    r -= q;
  }
  for (int i = 0; i < 4 && r; i++) {
    T q = tag(countr_zero(r) / 4);
    y += q;
    r -= q;
  }
  auto &a = get(x);
  auto &d = get(y);
  auto &e = get(r);
  array<I, 720> total;
  for (int i = 0; i < 720; i++) {
    I s = 0;
    for (int j = 16 * i; j < 16 * i + 16; j++) {
      I z = I(a[j]) * d[j] % P;
      s += z * (I(e[j]) * coeff[j] % P);
    }
    total[i] = s % P;
  }
  auto &m = it->second;
  m.assign(cnt[k], 0);
  for (int s = 0; s < 64; s++)
    if (popcount((unsigned)s) <= k) {
      auto &S = st[s];
      for (int i = 0; i < 720; i++)
        m[S.perm[i]] += total[i];
    }
  return m;
}
void load(const char *f) {
  ifstream in(f);
  for (auto &m : G)
    for (auto &v : m)
      for (auto &x : v)
        in >> x;
  for (int l = 0; l < 11520; l++) {
    group b;
    for (auto &v : b.g)
      for (auto &x : v)
        in >> x;
    for (auto &v : b.h)
      for (auto &x : v)
        in >> x;
    for (auto &x : b.p)
      in >> x;
    in >> b.s;
    assert(in);
    B.push_back(b);
  }
  sort(B.begin(), B.end());
  for (int i = 0; i < 11520; i++)
    assert((i % 16 == 0) == (i == 0 || B[i].p != B[i - 1].p));
  int offset = 0;
  for (int k = 0; k <= 6; k++) {
    for (int s = 0; s < 64; s++)
      if (popcount((unsigned)s) == k)
        st[s] = stage(s, offset);
    cnt[k] = offset;
  }
}
// The two SL(4) frames are independent. Use one pair with all Gauss
// pivots invertible. A change of prime may change the chosen pair.
void setup() {
  powers.clear();
  memo.clear();
  auto [x, xi] = randomFrame();
  M y, yi;
  while (true) {
    tie(y, yi) = randomFrame();
    bool ok = true;
    for (auto &g : B)
      if (!product(y, product(g.g, x))[0][0]) {
        ok = false;
        break;
      }
    if (ok)
      break;
  }
  H.clear();
  coeff.clear();
  for (auto &g : B) {
    auto u = product(y, product(g.g, x)), v = product(xi, product(g.h, yi));
    I l = u[0][0];
    assert(l && product(u, v) == unit());
    I inv = powm(l, P - 2);
    F v0;
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++)
        v0[i * 3 + j] = v[j + 1][i + 1] * inv % P;
      v0[9 + i] = u[0][i + 1] * inv % P;
    }
    H.push_back(v0);
    coeff.push_back(g.s * powm(l, 16));
  }
  for (int t = 0; t < 6; t++) {
    auto s = product(tr(x), product(G[t], x));
    for (int j = 0; j < 3; j++) {
      axis[t][j] = s[0][j + 1];
      axis[t][3 + j] = s[(j + 1) % 3 + 1][(j + 2) % 3 + 1];
    }
  }
}
// A sparse monomial contributes to one signed axis-momentum assignment.
using Pair = pair<T, I>;
using Terms = vector<Pair>;
Terms uCap[9][9], uEnd[9][3];
// Old creation ends have labels 0..2. A fresh letter on physical
// axis t has two labels 3+t and has an extra annihilation coefficient.
void filltags() {
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < 3; j++) {
      auto &e = uEnd[i][j];
      e.clear();
      if (i < 3)
        e.emplace_back(tag(3 * j + i), 1);
      else
        for (int k = 0; k < 3; k++)
          e.emplace_back(tag(3 * j + k), axis[i - 3][k]);
    }
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < 9; j++) {
      auto &e = uCap[i][j];
      e.clear();
      if (i == j)
        continue;
      if (i < 3 && j < 3)
        e.emplace_back(tag(9 + 3 - i - j), eps(i, j));
      if (i >= 3 && j < 3) {
        for (int k = 0; k < 3; k++)
          if (k != j)
            e.emplace_back(tag(9 + 3 - k - j), eps(k, j) * axis[i - 3][k]);
        e.emplace_back(0, axis[i - 3][3 + j]);
      }
      if (i < 3 && j >= 3) {
        for (int k = 0; k < 3; k++)
          if (k != i)
            e.emplace_back(tag(9 + 3 - k - i), -eps(k, i) * axis[j - 3][k]);
        e.emplace_back(0, -axis[j - 3][3 + i]);
      }
    }
}
int rank_map(Mat m) {
  if (m.empty())
    return 0;
  int d = m.size(), n = m.front().size(), r = 0;
  for (auto &v : m)
    for (I &x : v)
      x = x % P;
  for (int j = 0; j < n && r < d; j++) {
    int i = r;
    while (i < d && !m[i][j])
      i++;
    if (i == d)
      continue;
    swap(m[i], m[r]);
    I inv = powm(m[r][j], P - 2);
    for (int i = r + 1; i < d; i++) {
      I y = m[i][j] * inv % P;
      for (int h = j; h < n; h++)
        m[i][h] = (m[i][h] - y * m[r][h]) % P;
    }
    r++;
  }
  return r;
}
using Perm = array<int, N>;
struct word {
  int a, b, labels;
  int degree() const { return popcount((unsigned)labels); }
};
struct witness {
  int k;
  Perm mom;
  vector<word> w;
};
vector<vector<int>> parts[N + 1];
void initparts(int n, int old, int i, vector<int> &p) {
  if (!n) {
    parts[old].push_back(p);
    return;
  }
  for (int j = i; j <= n && j <= 5; j++) {
    p.push_back(j);
    initparts(n - j, old, j, p);
    p.pop_back();
  }
}
struct perm {
  Perm p;
  I s;
};
vector<perm> young;
int sign(Perm u, int n) {
  int v = 1;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++)
      if (u[i] < u[j])
        v = -v;
  return v;
}
void makeYoung(string q, int n) {
  Perm r = {}, c = {}, a = {}, b = {};
  int t = 0;
  for (int i = 0; i < (int)q.size(); i++)
    for (int j = 0; j < q[i] - '0'; j++) {
      c[t] = j;
      r[t] = i;
      a[t] = b[t] = t;
      t++;
    }
  vector<perm> rows, cols;
  do {
    bool aa = true, bb = true;
    for (int i = 0; i < n; i++) {
      aa &= r[i] == r[a[i]];
      bb &= c[i] == c[a[i]];
    }
    if (aa)
      rows.push_back({a, 1});
    if (bb)
      cols.push_back({a, sign(a, n)});
  } while (next_permutation(a.begin(), a.begin() + n));
  young.clear();
  for (auto &u : rows)
    for (auto &v : cols) {
      Perm x = {};
      for (int i = 0; i < n; i++)
        x[i] = u.p[v.p[i]];
      young.push_back({x, v.s});
    }
}
witness choose(int n, int k, int seed) {
  witness a;
  a.k = k;
  a.mom.fill(-1);
  Perm u = {};
  iota(u.begin(), u.end(), 0);
  for (int j = n - 1; j > 0; j--)
    swap(u[j], u[gen() % (j + 1)]);
  for (int i = 0; i < k; i++)
    a.mom[u[i]] = gen() % 5;
  auto &L = parts[n - k];
  int r = seed % L.size();
  int i = k;
  for (int m : L[r]) {
    word w = {};
    w.a = gen() % 3;
    w.b = gen() % 3;
    if (!(m % 2))
      while (w.b == w.a)
        w.b = gen() % 3;
    for (int j = 0; j < m; j++)
      w.labels |= 1 << u[i++];
    a.w.push_back(w);
  }
  return a;
}
// Contract all open chains contributing to a specified output word.
// Each ordering and each orientation enters exactly once.
Terms makebin(const vector<word> &w, const word &t) {
  Terms out;
  vector<int> order(w.size());
  iota(order.begin(), order.end(), 0);
  do {
    int m = w.size();
    for (int r = 0; r < (1 << m); r++) {
      int s = 1, p = -1;
      Terms v = {{0, 1}};
      auto mul = [&](const Terms &u) {
        if (u.empty())
          v.clear();
        else if (u.size() == 1) {
          for (auto &[x, y] : v) {
            x += u.front().first;
            y = y * u.front().second % P;
          }
        } else {
          Terms t;
          for (auto &[x, y] : v)
            for (auto &[a, b] : u)
              t.emplace_back(x + a, y * b % P);
          swap(v, t);
        }
      };
      for (int j = 0; j < m; j++) {
        auto [a, b, d] = w[order[j]];
        if (r >> j & 1) {
          swap(a, b);
          if (!(popcount((unsigned)d) & 1))
            s = -s;
        }
        if (!j)
          mul(uEnd[a][t.a]);
        else
          mul(uCap[p][a]);
        if (v.empty())
          break;
        p = b;
      }
      if (!v.empty())
        mul(uEnd[p][t.b]);
      for (auto &[x, y] : v)
        out.emplace_back(x, s * y);
    }
  } while (next_permutation(order.begin(), order.end()));
  sort(out.begin(), out.end());
  int l = 0;
  for (int i = 0; i < (int)out.size();) {
    int j = i + 1;
    I y = out[i].second;
    while (j < (int)out.size() && out[j].first == out[i].first)
      y += out[j++].second;
    if (y % P)
      out[l++] = {out[i].first, y % P};
    i = j;
  }
  out.resize(l);
  out.shrink_to_fit();
  return out;
}
unordered_map<T, Terms> cache;
const Terms &bin(const vector<word> &w, const word &t) {
  T a = 1;
  for (auto r : w)
    a = a * 64 + ((r.a * 3 + r.b) * 2 + (r.degree() & 1));
  a = a * 16 + t.a * 3 + t.b;
  auto [it, f] = cache.try_emplace(a);
  if (f)
    it->second = makebin(w, t);
  return it->second;
}
// An old momentum r_j pairs with the translated test delta_i - delta_5.
// A partial permutation can send at most one distinct input to 5.
struct indices {
  int e[6] = {}, s[6] = {}, n = 0;
  void calc(F d) {
    int mask = 0;
    for (int i = 0; i < 5; i++)
      if (d[i])
        mask |= 1 << i;
    for (int j = -1; j < 5; j++)
      if (j == -1 || d[j]) {
        int a = 0, u = 0, z = 1;
        for (int i = 0; i < 5; i++)
          if (d[i]) {
            int c = d[i] & 31;
            if (i == j) {
              c = 5;
              if (d[i] & 32)
                z = -1;
            } else if (c > 4) {
              z = 0;
              break;
            }
            if (u >> c & 1) {
              z = 0;
              break;
            }
            a = a * 6 + c;
            u |= 1 << c;
          }
        if (z) {
          e[n] = st[mask].idx[a];
          s[n] = z;
          assert(e[n] >= 0);
          n++;
        }
      }
  }
  I apply(T key) const {
    auto &m = sum(key);
    I v = 0;
    for (int i = 0; i < n; i++) {
      assert(e[i] < (int)m.size());
      v += s[i] * m[e[i]];
    }
    return v % P;
  }
};
// Store the common test index (5 on disagreement), parity and presence.
void append(int target, F &d, int source) {
  int v = d[source];
  int x = v ? (v & 31) : target;
  d[source] = 64 | (v ? (v ^ 32) & 32 : 32) | (x == target ? target : 5);
}
// Apply the Young symmetrizer, coalescing permutations with identical
// word assignments. The first skew label is the new one.
I entry(const witness &a, const witness &b, int n) {
  constexpr bool fresh = true;
  if (a.w.size() + fresh < b.w.size() || (b.w.empty() && !a.w.empty()))
    return 0;
  I z = 0;
  struct rec {
    int s;
    int f;
    indices ix;
    int set[N];
  };
  constexpr int R = N == 6 ? 720 : 5040;
  rec list[R];
  T distinct[R];
  assert(young.size() <= R);
  int l = 0;
  int binof[N]{}, pos[N]{}, t = 0;
  for (int i = 0; i < (int)b.w.size(); i++)
    for (int u = b.w[i].labels; u; u &= u - 1) {
      int j = countr_zero((unsigned)u);
      binof[j] = i;
      pos[j] = t++;
    }
  for (auto &[perm, sign0] : young) {
    int f = -1;
    F fixed = {};
    for (int i = 0; i < n; i++)
      if (a.mom[i] >= 0) {
        int t = b.mom[perm[i]];
        if (t < 0) {
          if (f >= 0 || !fresh) {
            f = -2;
            break;
          }
          f = i;
        } else
          append(t, fixed, a.mom[i]);
      }
    if (f == -2 || (fresh && f < 0))
      continue;
    int q = 0;
    Perm u = {};
    bool ok = true;
    auto &x = list[l];
    T key = f < 0 ? 0 : a.mom[f] + 1;
    if (fresh) {
      u[q++] = pos[perm[f]];
      x.set[0] = binof[perm[f]];
      key = key * 8 + x.set[0];
    }
    for (int j = 0; j < (int)a.w.size(); j++) {
      int prev = -1;
      for (int v = a.w[j].labels; v; v &= v - 1) {
        int t = perm[countr_zero((unsigned)v)];
        if (prev != -1 && binof[t] != prev) {
          ok = false;
          break;
        }
        u[q++] = pos[t];
        prev = binof[t];
      }
      if (!ok)
        break;
      x.set[j + fresh] = prev;
      key = key * 8 + prev;
    }
    if (!ok)
      continue;
    for (int i = 0; i < 5; i++)
      key = key * 128 + fixed[i];
    int p = 0;
    while (p < l && distinct[p] != key)
      p++;
    int s = sign0 * sign(u, q);
    if (p < l) {
      list[p].s += s;
      continue;
    }
    x.ix.n = 0;
    x.ix.calc(fixed);
    if (!x.ix.n)
      continue;
    x.s = s;
    x.f = f;
    distinct[l++] = key;
  }
  for (int i = 0; i < l; i++) {
    auto &x = list[i];
    if (!x.s)
      continue;
    vector<word> sets[N];
    if (fresh)
      sets[x.set[0]].push_back({3 + a.mom[x.f], 3 + a.mom[x.f], 1 << x.f});
    for (int j = 0; j < (int)a.w.size(); j++)
      sets[x.set[j + fresh]].push_back(a.w[j]);
    Terms r = {{0, x.s}}, c;
    bool done = false;
    for (int j = 0; j < (int)b.w.size(); j++) {
      assert(!sets[j].empty());
      auto &t = bin(sets[j], b.w[j]);
      if (t.empty()) {
        r.clear();
        break;
      }
      if (j + 1 == (int)b.w.size()) {
        for (auto [h, y] : r)
          for (auto [k, d] : t)
            z += (y * d % P) * x.ix.apply(h + k);
        done = true;
        break;
      }
      c.clear();
      c.reserve(t.size() * r.size());
      for (auto [h, y] : r)
        for (auto [k, d] : t)
          c.emplace_back(h + k, y * d % P);
      swap(c, r);
    }
    if (!done)
      for (auto [h, y] : r)
        z += y * x.ix.apply(h);
  }
  return z % P;
}
using pieces = vector<pair<string, int>>;
int dim(const pieces &p) {
  int n = 0;
  for (auto [r, x] : p)
    n += x;
  return n;
}
// Hashes discard redundant samples. A collision only discards a row
// or column and cannot increase any certified rank.
T fingerprint(const witness &a, int n, bool dual) {
  using Tag = unsigned __int128;
  map<Tag, int> seen;
  Perm vals;
  for (auto &[perm, sgn] : young) {
    if (dual) {
      for (int i = 0; i < n; i++)
        vals[perm[i]] = i;
    } else
      vals = perm;
    Tag key = 0;
    for (int i = 0; i < n; i++)
      if (a.mom[i] >= 0)
        key |= Tag(1 + a.mom[i]) << (4 * vals[i]);
    Perm gs = {};
    int t = 0;
    for (auto w : a.w) {
      int mask = 0;
      for (int x = w.labels; x; x &= x - 1) {
        int y = vals[countr_zero((unsigned)x)];
        mask |= 1 << y;
        gs[t++] = y;
      }
      key |= Tag(6 + min(w.a, w.b) * 3 + max(w.a, w.b))
             << (4 * countr_zero((unsigned)mask));
      for (int u = mask; u; u &= u - 1)
        key |= Tag(mask) << (4 * N + N * countr_zero((unsigned)u));
    }

    int r = 1;
    for (int i = 0; i < t; i++)
      for (int j = 0; j < i; j++) {
        int x = gs[i], y = gs[j];
        int dx = (key >> (4 * N + N * x)) & ((1 << N) - 1),
            dy = (key >> (4 * N + N * y)) & ((1 << N) - 1);
        if (dx == dy ? x < y
                     : countr_zero((unsigned)dx) < countr_zero((unsigned)dy))
          r = -r;
      }
    seen[key] += sgn * r;
  }
  T m = 0;
  int a0 = 0;
  for (auto [s, v] : seen)
    if (v) {
      if (!a0)
        a0 = v;
      m = m * 3471287 + s * 1111 + (a0 < 0 ? -v : v);
    }
  return m;
}
vector<witness> generate(const pieces &ls, int n, int k, bool dual, int extra) {
  vector<witness> out;
  for (auto [q, x] : ls) {
    int z = -1;
    for (int i = 0; i < (int)parts[n - k].size(); i++) {
      string s;
      for (int a : parts[n - k][i])
        s = to_string(a) + s;
      if (s.empty())
        s = "0";
      if (s == q)
        z = i;
    }
    assert(z >= 0);
    int m = (x * (120 + extra) + 99) / 100 + min(10, x + 2);
    set<T> prev;
    for (int i = 0; i < m * 120 && int(prev.size()) < m; i++) {
      auto a = choose(n, k, z);
      T key = fingerprint(a, n, dual);
      if (key && prev.insert(key).second)
        out.push_back(a);
    }
  }
  return out;
}
int rank_lower_bound(int n, int k, const pieces &a, const pieces &b) {
  constexpr int extra = N == 6 ? 25 : -10;
  if (!dim(a) || !dim(b))
    return 0;
  auto u = generate(a, n, k, false, extra);
  auto v = generate(b, n, k - 1, true, extra);
  Mat t(v.size(), vector<I>(u.size()));
  for (int i = 0; i < (int)u.size(); i++)
    for (int j = 0; j < (int)v.size(); j++)
      t[j][i] = entry(u[i], v[j], n);
  return rank_map(t);
}
int main(int argc, char **argv) {
  assert(argc == 2);
  load(argv[1]);
  setup();
  filltags();
  for (int i = 0; i <= N; i++) {
    vector<int> p;
    initparts(i, i, 1, p);
  }
  int n;
  string shape;
  int kmax;

  while (cin >> n >> shape >> kmax) {
    assert(n <= N);
    makeYoung(shape, n);
    vector<pieces> B(kmax + 1);
    vector<int> D;
    for (auto &p : B) {
      int m;
      cin >> m;
      while (m--) {
        string q;
        int x;
        cin >> q >> x;
        p.emplace_back(q, x);
      }
      D.push_back(dim(p));
    }
    cout << n << " " << shape << " sizes";
    for (int j = N == 6 ? 0 : 1; j <= kmax; j++)
      cout << " " << D[j];
    cout << flush;
    cout << " ranks";
    for (int k = N == 6 ? 1 : 2; k <= kmax; k++) {
      int v = rank_lower_bound(n, k, B[k], B[k - 1]);
      D[k] -= v;
      D[k - 1] -= v;
      cout << " " << v << flush;
    }
    if (N == 7) {
      assert(n == 7 && kmax == 3);
      assert(shape == "43" || shape == "4111" || shape == "421");
      assert(D[1] >= 0 && D[2] == (shape == "43" ? 0 : 1) && D[3] >= 0);
      cout << " bound " << D[2] << endl;
      continue;
    }
    // Dimensions in degrees 0..3. The incoming tests for degree 4
    // are deliberately omitted, and no conclusion uses its residual.
    cout << " bounds";
    for (int j = 0; j <= kmax; j++) {
      assert(D[j] >= 0);
      if (j == 4)
        continue;
      int goal = 0;
      if (!j) {
        if (shape == "1" || shape == "111" || shape == "2111" || shape == "221")
          goal = 1;
        if (shape == "11111")
          goal = 2;
      } else if (j == 1 && n == 6) {
        if (shape == "21111" || shape == "2211")
          goal = 2;
        if (shape == "222" || shape == "3111" || shape == "321")
          goal = 1;
      }
      assert(D[j] == goal);
      cout << " " << D[j];
    }
    cout << endl;
  }
}
