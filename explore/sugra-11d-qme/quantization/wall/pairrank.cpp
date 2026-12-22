// H^4 point tensor test, C++17. Input from pairrank.py.
#ifdef __ARM_FEATURE_DOTPROD
#include <arm_neon.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;

constexpr int P = 127, width = 9;
int N = 5;
using Row = vector<pair<int, int>>;
using Arr = array<int, 6>;
int inv[P];
int mod(int x) {
  x %= P;
  return x < 0 ? x + P : x;
}
// Each retained pivot belongs to the tested row span. A discarded residual
// can only reduce the lower bound. The automorphism pass has no discards.
struct Elim {
  vector<Row> A;
  int rank = 0, dropped = 0;

  int cap = 192;
  void add(Row &r) {
    if (r.empty())
      return;
    sort(r.begin(), r.end());
    int len = 0;
    for (int i = 0; i < (int)r.size();) {
      int j = i, z = 0;
      while (j < (int)r.size() && r[j].first == r[i].first) {
        z = mod(z + r[j].second);
        j++;
      }
      if (mod(z))
        r[len++] = {r[i].first, mod(z)};
      i = j;
    }
    r.resize(len);
    static Row nxt;
    int steps = 0;
    while (!r.empty()) {
      if ((int)r.size() > cap || ++steps > 500) {
        dropped++;
        return;
      }
      int col = r.front().first;
      auto &a = A[col];
      if (a.empty() || a.size() > r.size()) {
        int f = inv[r.front().second];
        for (auto &p : r)
          p.second = p.second * f % P;
        rank += a.empty();
        Row s(r);
        r = a;
        a.swap(s);
        if (r.empty())
          return;
      }
      nxt.clear();
      int f = P - r.front().second;
      size_t i = 1, j = 1;
      while (i < r.size() || j < a.size()) {
        if (j == a.size() || (i < r.size() && r[i].first < a[j].first))
          nxt.push_back(r[i++]);
        else {
          int v = a[j].second * f, c = a[j].first;
          j++;
          if (i < r.size() && r[i].first == c) {
            v += r[i].second;
            i++;
          }
          if (v % P)
            nxt.push_back({c, v % P});
        }
      }
      nxt.swap(r);
    }
  }
};
Elim el;
using W = uint64_t;
// Highest weight given by shape followed by zeros and -e2,-e1.
// The final zeros of shape are padding, not additional weight slots.
int e1, e2, rankgoal;
array<int, 4> shape;
int heights[10];
int pop(int m) { return __builtin_popcount(m); }
int first(int m) { return __builtin_ctz(m); }
int lex(int m) {
  int k = 0;
  for (; m; m &= m - 1)
    k = 6 * k + first(m);
  return k;
}
W bit(int m) { return W(1) << (4 * m); }
bool has(W w, int m) { return (w >> (4 * m)) & 15; }
int orient(const Arr &a, int n) {
  int z = 1;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (a[i] > a[j])
        z = -z;
  return z;
}
// Two columns L and R (height L >= height R).
int cmpcol[32][32];
struct Pair {
  int l, r;
  W m1, m2;
  int s1, s2;
  W m3;
  int s3;
};
vector<Pair> bad;
void init() {
  for (int m = 1; m < 32; m++)
    for (int n = 1; n < 32; n++)
      if (pop(m) >= pop(n)) {
        int i = m, j = n, w = 1;
        while (j) {
          if (first(i) > first(j))
            w = 0;
          i &= i - 1;
          j &= j - 1;
        }
        cmpcol[m][n] = w;
        if (m >= 16 || n >= 16 || w || (pop(m) == pop(n) && lex(m) > lex(n)))
          continue;
        Pair p{m, n, 0, 0, 0, 0, 0, 0};
        if (pop(n) == 1) {
          // C(L) p_d = sum_{x in L} C(L with x replaced by d) p_x
          int d = first(n);
          int a = 0;
          for (int k = m; k; k &= k - 1) {
            int x = first(k);
            auto w = bit(m - (1 << x) + n) + bit(1 << x);
            int s = (a % 2) ? -1 : 1;
            if (!a) {
              p.m1 = w;
              p.s1 = s;
            } else if (a == 1) {
              p.m2 = w;
              p.s2 = s;
            } else {
              p.m3 = w;
              p.s3 = s;
            }
            a++;
          }
          assert(d < first(m));
        } else if (pop(m) == 2) {
          assert(m == 9 && n == 6);
          p.m1 = bit(5) + bit(10);
          p.m2 = bit(3) + bit(12);
          p.s1 = 1;
          p.s2 = -1;
        } else {
          assert(pop(m) == 3 && pop(n) == 2);
          int i = first(15 ^ m), x = first(m & n);
          assert(n == ((1 << i) | (1 << x)));
          int u = (i % 2 ? -1 : 1) * (i > x ? -1 : 1);
          for (int j = 0; j < 4; j++)
            if (j != i && j != x) {
              W w = bit(15 ^ (1 << j)) + bit((1 << j) | (1 << x));
              int s = -u * (j % 2 ? -1 : 1) * (j > x ? -1 : 1);
              if (!p.m1) {
                p.m1 = w;
                p.s1 = s;
              } else {
                p.m2 = w;
                p.s2 = s;
              }
            }
        }
        bad.push_back(p);
      }
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
}
struct Table {
  W word = 0;
  Arr c{};
  array<int, width> cols{};
};
template <class F> void words(int n, F fun) {
  vector<int> masks[6];
  for (int i = 1; i < (1 << n); i++)
    masks[pop(i)].push_back(i);
  Table t;
  function<void(int)> rec = [&](int i) {
    if (i == shape[0]) {
      fun(t);
      return;
    }
    for (int m : masks[heights[i]]) {
      if (i && !cmpcol[t.cols[i - 1]][m])
        continue;
      for (int k = m; k; k &= k - 1)
        t.c[first(k)]++;
      if (n <= 4)
        t.word += bit(m);
      t.cols[i] = m;
      rec(i + 1);
      if (n <= 4)
        t.word -= bit(m);
      for (int k = m; k; k &= k - 1)
        t.c[first(k)]--;
    }
  };
  rec(0);
}
vector<Table> tabs;
unordered_map<W, Row> cache;
const Row &straight(W w) {
  auto pos = cache.find(w);
  if (pos != cache.end())
    return pos->second;
  for (const auto &p : bad)
    if (has(w, p.l) && has(w, p.r)) {
      W r = w - bit(p.l) - bit(p.r);
      map<int, int> a;
      for (auto [k, z] : straight(r + p.m1))
        a[k] += p.s1 * z;
      for (auto [k, z] : straight(r + p.m2))
        a[k] += p.s2 * z;
      if (p.s3)
        for (auto [k, z] : straight(r + p.m3))
          a[k] += p.s3 * z;
      Row g;
      for (auto [k, z] : a)
        if (mod(z))
          g.emplace_back(k, mod(z));
      return cache.emplace(w, std::move(g)).first->second;
    }
  cerr << "no bad pair " << w << " n=" << N << endl;
  abort();
}
int code(Arr a, int n) {
  int z = 0;
  for (int i = 0; i < n; i++)
    z = 6 * z + a[i];
  return z;
}
Arr identity() { return {0, 1, 2, 3, 4, 5}; }
struct Canon {
  int id = -1;
  Arr ip{};
  int s = 0;
};
struct Graph {
  Arr f{}, indeg{};
  vector<int> idx;
  vector<Arr> aut;
};
Canon can[2000];
vector<Graph> graphs;
Arr transform(Arr f, Arr p) {
  Arr g{};
  for (int i = 0; i < N; i++)
    g[p[i]] = p[f[i]];
  return g;
}
int nr = 0;
// Build a formal parametrization. Graph polynomial identities in
// dimension five can only reduce the image of this parametrization.
void setup() {
  nr = 0;
  graphs.clear();
  tabs.clear();
  cache.clear();
  el = Elim();
  fill(can, can + 2000, Canon{});
  words(N, [](Table t) {
    cache.emplace(t.word, Row{{(int)tabs.size(), 1}});
    tabs.push_back(t);
  });
  if (tabs.empty())
    return;
  Arr f{};
  function<void(int, int, int)> visit = [&](int i, int a, int b) {
    if (i < N) {
      if (a + b < N - i)
        for (int j = 0; j < N; j++)
          if (j != i) {
            f[i] = j;
            visit(i + 1, a, b);
          }
      if (a) {
        f[i] = 4;
        visit(i + 1, a - 1, b);
      }
      if (b) {
        f[i] = 5;
        visit(i + 1, a, b - 1);
      }
      return;
    }
    if (a || b || can[code(f, N)].s)
      return;
    Graph g;
    g.f = f;
    for (int j = 0; j < N; j++)
      g.indeg[f[j]]++;
    for (auto &t : tabs) {
      bool ok = true;
      for (int j = 0; j < N; j++)
        if (t.c[j] + g.indeg[j] < 2)
          ok = false;
      g.idx.push_back(ok ? nr++ : -1);
    }
    Arr p = identity();
    do {
      Arr h = transform(f, p), ip = identity();
      for (int j = 0; j < N; j++)
        ip[p[j]] = j;
      can[code(h, N)] = {(int)graphs.size(), ip, orient(p, N)};
      if (f == h && p != identity())
        g.aut.push_back(p);
    } while (next_permutation(p.begin(), p.begin() + N));
    graphs.push_back(g);
  };
  visit(0, e1, e2);
  el.A.resize(nr);
}
int permcol(int m, const Arr &p) {
  int w = 0, s = 1;
  for (int k = m; k; k &= k - 1) {
    int i = p[first(k)];
    if (w & (1 << i))
      return 0;
    if (pop(w >> (i + 1)) % 2)
      s = -s;
    w |= 1 << i;
  }
  return s * w;
}
void append(Row &row, int id, W w, int s) {
  auto &g = graphs[id];
  for (auto [k, z] : straight(w)) {
    int c = g.idx[k];
    if (c >= 0)
      row.emplace_back(c, mod(s * z));
  }
}
// Impose automorphism equations and the raising operator taking
// the second external coordinate to the first. Ranks in this pass
// are exact by the integral projectors with denominators prime to 127.
int autos() {
  Row row;
  el.cap = 2048;
  for (int id = 0; id < (int)graphs.size(); id++) {
    auto &g = graphs[id];
    for (auto &p : g.aut) {
      int sig = orient(p, N);
      for (int k = 0; k < (int)tabs.size(); k++) {
        if (g.idx[k] < 0)
          continue;
        W w = 0;
        int s = -sig;
        for (int j = 0; j < shape[0]; j++) {
          int h = permcol(tabs[k].cols[j], p);
          w += bit(abs(h));
          if (h < 0)
            s = -s;
        }
        row.clear();
        row.emplace_back(g.idx[k], 1);
        append(row, id, w, s);
        el.add(row);
      }
    }
  }

  if (e2) {
    set<int> seen;
    for (auto &g : graphs)
      for (int i = 0; i < N; i++)
        if (g.f[i] == 5) {
          Arr target = g.f;
          target[i] = 4;
          if (!seen.insert(code(target, N)).second)
            continue;
          for (int k = 0; k < (int)tabs.size(); k++) {
            if (g.idx[k] < 0)
              continue;
            row.clear();
            for (int j = 0; j < N; j++)
              if (target[j] == 4) {
                Arr f = target;
                f[j] = 5;
                auto c = can[code(f, N)];
                assert(c.s);
                int s = c.s;
                W w = 0;
                for (int u = 0; u < shape[0]; u++) {
                  int h = permcol(tabs[k].cols[u], c.ip);
                  w += bit(abs(h));
                  if (h < 0)
                    s = -s;
                }
                append(row, c.id, w, s);
              }
            el.add(row);
          }
        }
  }
  assert(!el.dropped);
  el.cap = 384;
  return el.rank;
}
// In the first family p repeats after D independent momentum labels.
// For two external coordinates also use all independent momenta with
// projected columns 3 and 4 in the span of (0,2) and (1,2), respectively.
// Power pairs are stored in base 32. See compatibility.md for the test.
int fact[12];
int D;
Arr pmap;
bool extcase = false;
bool mix = false, mix2 = false;
struct Term {
  int id, s;
  Arr src{};
  int u, v;
  int col[32][16];
};
vector<Term> terms;
void merge(Arr g, int i, int j) {
  Arr loc{};
  int k = 1;
  for (int a = 0; a <= N; a++)
    if (a != i && a != j)
      loc[a] = k++;
  for (int idx = 0; idx < 2; idx++) {
    int s = idx ? j : i, v = idx ? i : j;
    if (g[s] != (extcase ? v : pmap[v]))
      continue;
    int sg = ((i + j + idx) % 2) ? -1 : 1;
    Arr f{};
    function<void(int, int, int, int, int, int)> rec = [&](int a, int d0,
                                                           int d1, int l, int r,
                                                           int sign) {
      if (a > N) {
        if (l || r)
          return;
        auto b = can[code(f, N)];
        assert(b.s);
        Term t{};
        t.id = b.id;
        t.s = b.s * sg * sign;
        t.u = d0;
        t.v = d1;
        for (int j = 0; j <= N; j++)
          t.src[j] = b.ip[loc[j]];
        for (int m = 1; m < (1 << D); m++) {
          Arr p = t.src;
          t.col[m][0] = permcol(m, p);
          if (D <= N && (m & (1 << pmap[D]))) {
            p[pmap[D]] = t.src[D];
            t.col[m][1] = permcol(m, p);
          }
          if (mix && (m & 4)) {
            p = t.src;
            p[2] = t.src[D];
            t.col[m][4] = permcol(m, p);
            if (D < N && (m & 2)) {
              p[1] = t.src[D + 1];
              t.col[m][6] = permcol(m, p);
            }
          }
          if (mix2 && (m & 4)) {
            p = t.src;
            p[2] = t.src[D + 1];
            t.col[m][8] = permcol(m, p);
            if (m & 1) {
              p[0] = t.src[D];
              t.col[m][9] = permcol(m, p);
            }
          }
          p = t.src;
          if (D < N && (m & (1 << pmap[D + 1]))) {
            p[pmap[D + 1]] = t.src[D + 1];
            t.col[m][2] = permcol(m, p);
            if ((m & (1 << pmap[D])) && pmap[D] != pmap[D + 1]) {
              p[pmap[D]] = t.src[D];
              t.col[m][3] = permcol(m, p);
            }
          }
        }
        terms.push_back(t);
        return;
      }
      if (a == s) {
        rec(a + 1, d0, d1, l, r, sign);
        return;
      }
      if (extcase) {
        if (l && (g[a] == D || g[a] == 0)) {
          f[loc[a]] = 4;
          rec(a + 1, d0 + (g[a] == 0), d1, l - 1, r, g[a] == 0 ? -sign : sign);
        }
        if (l && g[a] == 2 && mix) {
          f[loc[a]] = 4;
          rec(a + 1, d0 + 32, d1, l - 1, r, -sign);
        }
        if (r && g[a] == 2 && mix2) {
          f[loc[a]] = 5;
          rec(a + 1, d0, d1 + 32, l, r - 1, -sign);
        }
        if (r && (g[a] == D + 1 || (g[a] == 1 && D < N))) {
          f[loc[a]] = 5;
          rec(a + 1, d0, d1 + (g[a] == 1), l, r - 1, g[a] == 1 ? -sign : sign);
        }
        if (g[a] <= N && loc[a] != loc[g[a]]) {
          f[loc[a]] = loc[g[a]];
          rec(a + 1, d0, d1, l, r, sign);
        }
        return;
      }
      if (g[a] >= D) {
        f[loc[a]] = 4 + g[a] - D;
        rec(a + 1, d0, d1, l, r, sign);
        return;
      }
      for (int b = 0; b <= N; b++)
        if (pmap[b] == g[a] && loc[b] != loc[a]) {
          f[loc[a]] = loc[b];
          rec(a + 1, d0 + (b == D), d1 + (b == D + 1), l, r, sign);
        }
    };
    if (extcase)
      rec(0, 0, 0, e1, e2, 1);
    else
      rec(0, v == D, v == D + 1, 0, 0, 1);
  }
}
// Transpose substitution on ordinary leading minors. Equal columns
// are expanded as a multiset with their multinomial coefficient.
void project(Row &row, const Table &t, int u, int v) {
  for (auto &b : terms) {
    int a = u - b.u, c = v - b.v;
    if (a < 0 || c < 0)
      continue;
    if (u % 32 < b.u % 32 || v % 32 < b.v % 32)
      continue;
    auto loop = [&](auto &&self, int k, int i, int j, W w, int s, int last,
                    int count) -> void {
      if (k == shape[0]) {
        if (!i && !j)
          append(row, b.id, w, s);
        return;
      }
      auto &os = b.col[t.cols[k]];
      int start = 0;
      if (k && t.cols[k - 1] == t.cols[k]) {
        start = last;
      } else {
        last = -1;
        int m = 1;
        while (k + m < shape[0] && t.cols[k + m] == t.cols[k])
          m++;
        if (m > 1)
          s = s * fact[m] % P;
      }
      for (int d = start; d <= (j >= 32 ? 8 : 0) + (i >= 32 ? 4 : 0) +
                                   (j % 32 ? 2 : 0) + (i % 32 ? 1 : 0);
           d++) {
        if (((d & 1) && !(i % 32)) || ((d & 2) && !(j % 32)) ||
            ((d & 4) && i < 32) || ((d & 8) && j < 32) || !os[d])
          continue;
        int n = d == last ? count + 1 : 1;
        int z = n > 1 ? s * inv[n] % P : s;
        self(self, k + 1, i - (d & 1) - 8 * (d & 4),
             j - ((d & 2) >> 1) - 4 * (d & 8), w + bit(abs(os[d])),
             os[d] < 0 ? -z : z, d, n);
      }
    };
    loop(loop, 0, a, c, 0, b.s, -1, 0);
  }
}
vector<Arr> progs;
void programs() {
  progs.clear();
  Arr g{};
  set<int> seen;
  if (extcase) {
    function<void(int)> rec = [&](int i) {
      if (i <= N) {
        for (int j = 0; j < 5; j++)
          if (j != i) {
            g[i] = j;
            rec(i + 1);
          }
        return;
      }
      Arr h{};
      for (int j = 0; j <= N; j++)
        h[g[j]]++;
      if (h[0] + h[2] + h[D] < e1 || h[1] + h[2] + h[D + 1] < e2)
        return;
      if (N == 3 && h[4] != e2)
        return;
      progs.push_back(g);
    };
    rec(0);
    sort(progs.begin(), progs.end(), [&](Arr x, Arr y) {
      auto key = [&](Arr a) {
        Arr h{};
        for (int j = 0; j <= N; j++)
          h[a[j]]++;
        return make_pair(abs(h[D] - e1 - 1) + abs(h[D + 1] - e2 - 1), a);
      };
      return key(x) < key(y);
    });
    return;
  }
  function<void(int, int, int)> rec = [&](int i, int a, int b) {
    if (i <= N) {
      if (a + b < N + 1 - i)
        for (int j = 0; j < D; j++)
          if (j != pmap[i]) {
            g[i] = j;
            rec(i + 1, a, b);
          }
      if (a) {
        g[i] = D;
        rec(i + 1, a - 1, b);
      }
      if (b) {
        g[i] = D + 1;
        rec(i + 1, a, b - 1);
      }
      return;
    }
    if (a || b || seen.count(code(g, N + 1)))
      return;
    Arr p = identity();
    int base = N + 1 - D;
    do {
      Arr z{};
      for (int j = 0; j <= N; j++)
        z[p[j]] = p[g[j]];
      seen.insert(code(z, N + 1));
    } while (next_permutation(p.begin() + base, p.begin() + D));
    progs.push_back(g);
  };
  rec(0, e1, e2);
}
// Matrix product with integral entries, reduced modulo 127 only after each
// panel. A dot product contains at most 64 products of integers <= 127.
using Cell = uint32_t;
void multiply(int m, int n, int k, const Cell *a, int da, const Cell *b, int db,
              Cell *c, int dc, bool add) {
  assert(k <= 64);
  int row = 0;
#ifdef __ARM_FEATURE_DOTPROD
  constexpr int B = 4;
  const int block = 4 * B, pad = (k + 15) / 16 * 16;
  vector<uint8_t> left(m * pad), right(pad * block);
  for (int i = 0; i < m; i++)
    for (int t = 0; t < k; t++)
      left[i * pad + t] = a[i * da + t];
  for (; row + block <= n; row += block) {
    for (int t = 0; t < k; t++)
      for (int x = 0; x < block; x++)
        right[(t / 4) * block * 4 + x * 4 + t % 4] = b[t * db + row + x];
    int i = 0;
    for (; i + 4 <= m; i += 4) {
      uint32x4_t out[4][B];
      for (int u = 0; u < 4; u++)
        for (int x = 0; x < B; x++)
          out[u][x] =
              add ? vld1q_u32(c + (i + u) * dc + row + 4 * x) : vdupq_n_u32(0);
      for (int t = 0; t < k; t += 16) {
        uint8x16_t inputs[4];
        for (int u = 0; u < 4; u++)
          inputs[u] = vld1q_u8(left.data() + (i + u) * pad + t);
        for (int x = 0; x < B; x++) {
#define UPDATE_LANE(j)                                                         \
  {                                                                            \
    auto v = vld1q_u8(right.data() + t * block + 16 * (j * B + x));            \
    for (int u = 0; u < 4; u++)                                                \
      out[u][x] = vdotq_laneq_u32(out[u][x], v, inputs[u], j);                 \
  }
          UPDATE_LANE(0)
          UPDATE_LANE(1)
          UPDATE_LANE(2)
          UPDATE_LANE(3)
#undef UPDATE_LANE
        }
      }
      for (int u = 0; u < 4; u++)
        for (int x = 0; x < B; x++)
          vst1q_u32(c + (i + u) * dc + row + 4 * x, out[u][x]);
    }
    for (; i < m; i++)
      for (int x = 0; x < block; x++) {
        Cell v = add ? c[i * dc + row + x] : 0;
        for (int t = 0; t < k; t++)
          v += a[i * da + t] * b[t * db + row + x];
        c[i * dc + row + x] = v;
      }
  }
#endif
  for (int i = 0; i < m; i++)
    for (int j = row; j < n; j++) {
      Cell v = add ? c[i * dc + j] : 0;
      for (int t = 0; t < k; t++)
        v += a[i * da + t] * b[t * db + j];
      c[i * dc + j] = v;
    }
}

int snap(Cell x) { return x % P; }
int ge(Cell *mat, int nr, int nc) {
  int rank = 0;
  constexpr int BW = 64;
  vector<Cell> C(nr * BW), Tmp(BW * nc), T(BW * BW);
  auto M = [&](int i) { return mat + size_t(i) * nc; };
  auto L = [&](int i) { return C.data() + i * BW; };
  for (int off = 0; off < nc && rank < nr; off += BW) {
    int end = min(nc, off + BW), start = rank, b = 0;
    for (int j = off; j < end && rank < nr; j++) {
      int i = rank;
      while (i < nr && !snap(M(i)[j]))
        i++;
      if (i == nr)
        continue;
      if (i != rank) {
        swap_ranges(M(i) + off, M(i) + nc, M(rank) + off);
        swap_ranges(L(i), L(i) + b, L(rank));
      }
      int f = inv[snap(M(rank)[j])];
      auto p = M(rank);
      for (int u = j; u < end; u++)
        p[u] = snap(f * snap(p[u]));
      L(rank)[b] = f;
      for (i = rank + 1; i < nr; i++) {
        auto v = M(i);
        Cell c = P - snap(v[j]);
        L(i)[b] = c;
        if (c != P)
          for (int u = j + 1; u < end; u++)
            v[u] += c * p[u];
      }
      ++rank;
      ++b;
    }
    if (!b || end == nc)
      continue;
    int n = nc - end;
    for (int i = 0; i < b; i++) {
      Cell *a = T.data() + i * BW;
      auto f = L(start + i);
      for (int j = 0; j < b; j++) {
        int x = int(i == j);
        for (int u = 0; u < i; u++)
          x += int(f[u]) * int(T[u * BW + j]);
        a[j] = x % P * int(f[i]) % P;
      }
    }
    multiply(b, n, b, T.data(), BW, M(start) + end, nc, Tmp.data(), nc, false);
    for (int i = 0; i < b; i++)
      for (int j = 0; j < n; j++)
        Tmp[i * nc + j] = snap(Tmp[i * nc + j]);
    if (nr > rank) {
      multiply(nr - rank, n, b, L(rank), BW, Tmp.data(), nc, M(rank) + end, nc,
               true);
      for (int i = rank; i < nr; i++)
        for (int j = end; j < nc; j++)
          M(i)[j] = snap(M(i)[j]);
    }
  }
  return rank;
}
// Eliminate the symmetry constraints first and store only linear
// combinations of test rows. This changes no rank lower bound into an
// upper bound. The deterministic choices require no probability estimate.
struct Dense {
  vector<Row> translate;
  vector<Cell> mat;
  int ncols = 0, nrows = 0, added = 0;
  mt19937 rng;
  void prepare(int goal) {
    translate.assign(nr, {});
    for (int i = nr - 1; i >= 0; i--) {
      auto &a = el.A[i];
      if (a.empty()) {
        translate[i] = {{ncols++, 1}};
        continue;
      }
      map<int, int> z;
      for (auto [k, c] : a)
        if (k != i) {
          for (auto [x, s] : translate[k])
            z[x] = mod(z[x] - c * s);
        }
      for (auto [x, c] : z)
        if (c)
          translate[i].emplace_back(x, c);
    }
    nrows = min(ncols + 80, goal + 256);
    mat.assign(size_t(ncols) * nrows, 0);
    added = 0;
  }
  void add(const Row &r) {
    if (r.empty())
      return;
    added++;
    int row = rng() % nrows, z = 1 + rng() % (P - 1);
    Cell *a = mat.data() + size_t(ncols) * row;
    for (auto [c, x] : r)
      for (auto [j, v] : translate[c]) {
        a[j] += z * x % P * v % P;
        if (a[j] > 65536)
          a[j] = snap(a[j]);
      }
  }
  int rank() {
    for (auto &v : mat)
      v = snap(v);
    return ge(mat.data(), nrows, ncols);
  }
};
// Return a lower bound on d at a single highest weight. The last pass
// broadens the finite test family only if the smaller one leaves a gap.
int solve(int n, int maxord, int goal) {
  N = n;
  setup();
  if (!nr)
    return 0;
  int aut = autos();
  int ext = int(e1 > 0) + int(e2 > 0);
  bool useDense = e2 && N == 4;
  Dense dense;
  if (useDense)
    dense.prepare(goal);
  for (int mode = useDense; mode <= (e2 > 0); mode++) {
    extcase = mode;
    D = min(N + 1, 5 - ext);
    pmap = identity();
    if (D <= N)
      pmap[D] = 0;
    if (D < N)
      pmap[D + 1] = 1;
    programs();
    if (!goal)
      goal = nr - aut;
    vector<Table> test;
    words(D, [&](Table t) { test.push_back(t); });
    Row row;
    for (int pass = 2; pass <= maxord; pass++) {
      if (pass > 2 && (N < D || (!useDense && pass > 5)))
        break;
      int r = pass - 2;
      static int choices[][4] = {
          {2, 2, 0, 0}, {2, 3, 0, 0}, {2, 4, 0, 0}, {2, 2, 1, 0}, {2, 3, 1, 0},
          {2, 4, 1, 0}, {2, 5, 1, 0}, {2, 6, 1, 0}, {3, 2, 1, 0}, {3, 3, 1, 0},
          {4, 3, 1, 0}, {3, 2, 2, 0}, {3, 3, 2, 0}, {4, 3, 2, 0}, {4, 4, 2, 0},
          {3, 3, 1, 1}, {4, 3, 2, 1}, {4, 4, 2, 2}, {5, 3, 2, 1}, {2, 3, 1, 1},
          {3, 3, 2, 1}, {3, 4, 1, 2}, {5, 4, 3, 1}, {4, 4, 3, 1}, {3, 3, 2, 2},
          {5, 5, 2, 2}, {2, 2, 1, 0}, {2, 2, 1, 1}, {2, 2, 1, 2}, {2, 2, 2, 0},
          {2, 2, 2, 1}, {2, 2, 2, 2}, {3, 2, 1, 0}, {3, 2, 1, 1}, {3, 2, 1, 2},
          {3, 2, 2, 0}, {3, 2, 2, 1}, {3, 2, 2, 2}, {3, 3, 1, 0}, {3, 3, 1, 1},
          {3, 3, 1, 2}, {3, 3, 2, 0}, {3, 3, 2, 1}, {3, 3, 2, 2}, {4, 2, 1, 0},
          {4, 2, 1, 1}, {4, 2, 1, 2}, {4, 2, 2, 0}, {4, 2, 2, 1}, {4, 2, 2, 2},
          {4, 2, 3, 0}, {4, 2, 3, 1}, {4, 2, 3, 2}, {4, 3, 1, 0}, {4, 3, 1, 1},
          {4, 3, 1, 2}, {4, 3, 2, 0}, {4, 3, 2, 1}, {4, 3, 2, 2}, {4, 3, 3, 0},
          {4, 3, 3, 1}, {4, 3, 3, 2}, {4, 4, 1, 0}, {4, 4, 1, 1}, {4, 4, 1, 2},
          {4, 4, 1, 3}, {4, 4, 2, 0}, {4, 4, 2, 1}, {4, 4, 2, 2}, {4, 4, 2, 3},
          {4, 4, 3, 0}, {4, 4, 3, 1}, {4, 4, 3, 2}, {4, 4, 3, 3}, {5, 2, 1, 0},
          {5, 2, 1, 1}, {5, 2, 1, 2}, {5, 2, 2, 0}, {5, 2, 2, 1}, {5, 2, 2, 2},
          {5, 2, 3, 0}, {5, 2, 3, 1}, {5, 2, 3, 2}, {5, 3, 1, 0}, {5, 3, 1, 1},
          {5, 3, 1, 2}, {5, 3, 2, 0}, {5, 3, 2, 1}, {5, 3, 2, 2}, {5, 3, 3, 0},
          {5, 3, 3, 1}, {5, 3, 3, 2}, {5, 4, 1, 0}, {5, 4, 1, 1}, {5, 4, 1, 2},
          {5, 4, 1, 3}, {5, 4, 2, 0}, {5, 4, 2, 1}, {5, 4, 2, 2}, {5, 4, 2, 3},
          {5, 4, 3, 0}, {5, 4, 3, 1}, {5, 4, 3, 2}, {5, 4, 3, 3}, {5, 5, 1, 0},
          {5, 5, 1, 1}, {5, 5, 1, 2}, {5, 5, 1, 3}, {5, 5, 2, 0}, {5, 5, 2, 1},
          {5, 5, 2, 2}, {5, 5, 2, 3}, {5, 5, 3, 0}, {5, 5, 3, 1}, {5, 5, 3, 2},
          {5, 5, 3, 3}};
      assert(r < int(sizeof(choices) / sizeof(choices[0])));
      auto q = choices[r];
      mix = (useDense && q[2]) || (N == 3 && extcase && pass >= 4);
      mix2 = useDense && q[3];
      int wantu = N >= D ? (useDense ? q[0] : pass) : 0,
          wantv = N > D ? q[1] : 0;
      if (useDense)
        for (int j = progs.size(); j > 1; j--)
          swap(progs[j - 1], progs[dense.rng() % j]);
      int npr = 0;
      for (auto &g : progs) {
        int limit = pass == 2   ? 160
                    : pass < 5  ? 60
                    : pass == 5 ? 140
                    : pass <= 9 ? 100
                                : 80;
        if (maxord > 27)
          limit = pass <= 27 ? 240 : 420;
        if (useDense && ++npr > limit)
          break;
        terms.clear();
        for (int i = 0; i <= N; i++)
          for (int j = i + 1; j <= N; j++)
            merge(g, i, j);
        if (terms.empty())
          continue;
        Arr incoming{};
        for (int i = 0; i <= N; i++)
          incoming[g[i]]++;
        int u = wantu, v = wantv;
        if (extcase) {
          u += e1 - incoming[D];
          if (N > D)
            v += e2 - incoming[D + 1];
          if (u < 0 || v < 0)
            continue;
        }
        if (mix) {
          int x = N == 3 ? 1 : q[2];
          if (u < x)
            continue;
          u += 31 * x;
          incoming[2] -= x;
        }
        if (mix2) {
          if (v < q[3])
            continue;
          v += 31 * q[3];
          incoming[2] -= q[3];
        }
        if (N >= D)
          incoming[0] -= u % 32;
        if (N > D)
          incoming[1] -= v % 32;
        for (auto &t : test) {
          bool ok = true;
          for (int i = 0; i < D; i++)
            if (incoming[i] + t.c[i] < 2)
              ok = false;
          if (!ok)
            continue;
          row.clear();
          project(row, t, u, v);
          if (useDense)
            dense.add(row);
          else
            el.add(row);
          if (el.rank - aut >= goal)
            return el.rank - aut;
        }
      }
    }
  }
  if (useDense) {
    return dense.rank();
  }
  return el.rank - aut;
}
int main() {
  init();
  fact[0] = 1;
  for (int i = 1; i < 12; i++)
    fact[i] = fact[i - 1] * i % P;
  while (cin >> shape[0] >> shape[1] >> shape[2] >> shape[3] >> e1 >> e2 >>
         rankgoal) {
    assert(shape[0] <= width && shape[0] >= shape[1] && shape[1] >= shape[2] &&
           shape[2] >= shape[3] && shape[3] >= 0);
    assert(e1 >= e2 && e2 >= 0 && e1 + e2 <= 4 && rankgoal > 0);
    for (int i = 0; i < shape[0]; i++) {
      heights[i] = 0;
      for (auto s : shape)
        heights[i] += s > i;
    }
    int a = solve(3, 5, 0);
    int passes = !e2             ? 5
                 : shape[2] <= 3 ? 9
                 : shape[2] == 4 ? 11
                 : shape[2] <= 6 ? 15
                                 : 27;
    int b = solve(4, passes, rankgoal - a);
    if (e2 && a + b < rankgoal && passes < 27)
      b = max(b, solve(4, 27, rankgoal - a));
    if (e2 && a + b < rankgoal)
      b = max(b, solve(4, 60, rankgoal - a));
    for (int i : shape)
      cout << i << " ";
    cout << e1 << " " << e2 << " " << rankgoal << " " << a << " " << b << " "
         << rankgoal - a - b << endl;
    if (a + b > rankgoal)
      return 3;
  }
}
