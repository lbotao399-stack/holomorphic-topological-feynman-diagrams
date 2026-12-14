// Ordered exterior expansion of ten constant insertions, then the one-form
// differential. Build with -ftrapv. Each fused list has eight vectors first.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

using namespace std;
using Z = long long;
using V = array<Z, 5>;
using Exterior = vector<pair<int, Z>>;
using Components = array<Exterior, 5>;
using Order = array<int, 9>;
const V zero{};

V add(V a, V b) {
  for (int i = 0; i < 5; ++i) a[i] += b[i];
  return a;
}

V mul(Z k, V a) {
  for (Z &x : a) x *= k;
  return a;
}

Z dot(V a, V b) {
  Z d = 0;
  for (int i = 0; i < 5; ++i) d += a[i] * b[i];
  return d;
}

V axis(int j) {
  V a{};
  if (j > 0) a[j - 1] = 1;
  else a[-1 - j] = -1;
  return a;
}

int parity(int k) { return k % 2 ? -1 : 1; }
int odd(int mask) { return __builtin_popcount(mask) % 2; }
signed char eps[5][5][5][5][5], sign_table[1024][1024];
array<int, 10> lo{}, hi{};

void init() {
  for (int a = 0, h = 0; a < 5; ++a)
    for (int b = a + 1; b < 5; ++b, ++h) {
      lo[h] = a;
      hi[h] = b;
    }
  array<int, 5> v{0, 1, 2, 3, 4};
  do {
    int s = 1;
    for (int i = 1; i < 5; ++i)
      for (int j = 0; j < i; ++j)
        if (v[i] < v[j]) s = -s;
    eps[v[0]][v[1]][v[2]][v[3]][v[4]] = s;
  } while (next_permutation(v.begin(), v.end()));
  for (int i = 0; i < 1024; ++i)
    for (int j = 0; j < 1024; ++j) if (!(i & j)) {
      int d = 0;
      for (int k = 0; k < 10; ++k)
        if (i >> k & 1) d += __builtin_popcount(j & ((1 << k) - 1));
      sign_table[i][j] = parity(d);
    }
}

V sharp(V a, V b, V c, V d) {
  V v{};
  for (int i = 0; i < 5; ++i) if (a[i])
    for (int j = 0; j < 5; ++j) if (b[j])
      for (int k = 0; k < 5; ++k) if (c[k])
        for (int l = 0; l < 5; ++l) if (d[l])
          for (int m = 0; m < 5; ++m)
            v[m] += a[i] * b[j] * c[k] * d[l] * eps[i][j][k][l][m];
  return v;
}

Exterior trim(const array<Z, 1024>& a) {
  Exterior r;
  for (int i = 0; i < 1024; ++i)
    if (a[i]) r.emplace_back(i, a[i]);
  return r;
}

Exterior join(const Exterior& a, const Exterior& b) {
  array<Z, 1024> t{};
  for (auto [i, x] : a)
    for (auto [j, y] : b)
      if (!(i & j)) t[i | j] += x * y * sign_table[i][j];
  return trim(t);
}

Exterior linear(const Components& a, V b) {
  array<Z, 1024> t{};
  for (int u = 0; u < 5; ++u) if (b[u])
    for (auto [i, x] : a[u]) t[i] += x * b[u];
  return trim(t);
}

// The two potentials appear in order s, t in [a s b t c].
Exterior pairforms(V a, const Components& s, V b, const Components& t, V c) {
  array<Z, 1024> z{};
  for (int u = 0; u < 5; ++u)
    for (int v = 0; v < 5; ++v) {
      Z d = dot(sharp(a, axis(1+u), b, axis(1+v)), c);
      if (!d) continue;
      for (auto [i, x] : s[u])
        for (auto [j, y] : t[v])
          if (!(i & j)) z[i | j] += d * x * y * sign_table[i][j];
    }
  return trim(z);
}

struct Wave { V q, u; };

struct Generator {
  Components X, F;
  explicit Generator(Wave w, bool vector_input) {
    // A mask records which of the ten basis generators hit this slot.
    array<V, 1024> t{};
    t[0] = w.u;
    for (int k = 0; k < 10; ++k)
      for (int i = 0; i < (1 << k); ++i) if (t[i] != zero) {
        V u = t[i], v{};
        int l = lo[k], h = hi[k];
        if (vector_input ^ odd(i)) {
          v[l] = u[h];
          v[h] = -u[l];
        } else {
          v = sharp(axis(l+1), axis(h+1), w.q, u);
        }
        t[i + (1 << k)] = v;
      }
    for (int i = 0; i < 1024; ++i) {
      Components& a = (vector_input ^ odd(i)) ? X : F;
      for (int k = 0; k < 5; ++k)
        if (t[i][k]) a[k].emplace_back(i, t[i][k]);
    }
  }
};

Z coeff(const Exterior* a[], int n) {
  // Sorting short lists first keeps the sparse products small.
  int s = 1;
  for (int k = 0; k < n; ++k) if (a[k]->empty()) return 0;
  for (int k = 1; k < n; ++k)
    for (int j = k; j > 0 && a[j]->size() < a[j-1]->size(); --j) {
      if (odd(a[j]->front().first) && odd(a[j-1]->front().first)) s = -s;
      swap(a[j], a[j-1]);
    }
  Exterior p = join(*a[0], *a[1]);
  for (int k = 2; k < n-1 && !p.empty(); ++k) p = join(p, *a[k]);
  Z d = 0;
  for (auto [i, x] : p)
    for (auto [j, y] : *a[n-1])
      if ((i ^ j) == 1023) d += x * y * sign_table[i][j];
  return s * d;
}

int order_sign(Order b, int x) {
  // Grade the original eight odd tests. The seed has x vector slots.
  int s = 0, flips = 0, prev = 0;
  for (int i = 0; i < 9; ++i) {
    if (b[i] != 8)
      for (int j = 0; j < i; ++j) s += b[j] != 8 && b[j] > b[i];
    if ((i < x) != (b[i] != 8)) {
      s += prev;
      ++flips;
    }
    prev += b[i] != 8;
  }
  assert(flips % 2 == 0);
  return parity(s + flips/2);
}

Z eval(int seed, array<Wave, 9> waves) {
  V q[9], co[9][9][9][9];
  vector<Generator> g;
  Exterior letters[9][9];
  V sum{};
  for (int i = 0; i < 9; ++i) {
    q[i] = waves[i].q;
    sum = add(sum, q[i]);
    assert(i == 8 || !dot(q[i], waves[i].u));
    g.emplace_back(waves[i], i < 8);
  }
  assert(sum == zero);
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j) letters[i][j] = linear(g[i].X, q[j]);
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j)
      for (int k = 0; k < 9; ++k)
        for (int h = 0; h < 9; ++h)
          co[i][j][k][h] = sharp(q[i], q[j], q[k], q[h]);
  Z total = 0;
  Order b{0, 1, 2, 3, 4, 5, 6, 7, 8};
  do {
    if (seed == 3) {
      constexpr int src[8] = {7, 3, 1, 7, 1, 0, 5, 6};
      Z d = dot(co[b[3]][b[4]][b[6]][b[7]], q[b[8]]);
      if (!d) continue;
      V v = co[b[8]][b[0]][b[1]][b[2]];
      if (v == zero) continue;
      Exterior last = linear(g[b[8]].F, mul(-1, v));
      const Exterior* terms[9];
      for (int i = 0; i < 8; ++i) terms[i] = &letters[b[i]][b[src[i]]];
      terms[8] = &last;
      total += d * order_sign(b, 8) * coeff(terms, 9);
      continue;
    }
    int i=b[0], j=b[1], k=b[2], m=b[3], e=b[4], f=b[5], a=b[6], r=b[7], c=b[8];
    if (letters[i][a].empty() || letters[j][r].empty() ||
        letters[k][c].empty() || letters[m][f].empty()) continue;
    Exterior h1, h2, h3, h4;
    int sig = 1;
    if (seed == 1) {
      // [Fa r i j] [Fr c k m] [Fc a Fe] [r a Ff e].
      V x=co[a][r][i][j], y=co[r][c][k][m], z=co[r][a][f][e];
      if (x == zero || y == zero || z == zero) continue;
      h2 = linear(g[f].F, mul(-1, z));
      h3 = linear(g[a].F, mul(-1, x));
      h4 = linear(g[r].F, mul(-1, y));
      if (h2.empty() || h3.empty() || h4.empty()) continue;
      h1 = pairforms(q[e], g[e].F, q[c], g[c].F, q[a]);
      // Group e,c before f,a,r. c passes three other potential slots.
      if (c != 8) sig = parity((f != 8) + (a != 8) + (r != 8));
    } else {
      // [Fa Fr i] [r c j Fe] [c a k Ff] [Fc a m e].
      V x=co[r][c][j][e], y=co[c][a][k][f], z=co[c][a][m][e];
      if (x == zero || y == zero || z == zero) continue;
      h1 = linear(g[e].F, x);
      h2 = linear(g[f].F, y);
      h4 = linear(g[c].F, mul(-1, z));
      if (h1.empty() || h2.empty() || h4.empty()) continue;
      h3 = pairforms(q[a], g[a].F, q[r], g[r].F, q[i]);
    }
    const Exterior* terms[8] = {&letters[i][a], &letters[j][r], &letters[k][c],
                                &letters[m][f], &h1, &h2, &h3, &h4};
    total += sig * order_sign(b, 4) * coeff(terms, 8);
  } while (next_permutation(b.begin(), b.end()));
  return total;
}

int main() {
  init();
  int labels[10] = {2, 3, 4, 5, -1, -2, -4, -3, -5, 1};
  int axes[10] = {3, 4, 5, 2, 2, 1, 1, 1, 1, 2};
  array<Wave, 10> w;
  for (int i = 0; i < 10; ++i) w[i] = {axis(labels[i]), axis(axes[i])};
  Z sums[3]{};
  cout << "i\tj\tseed1\tseed2\tseed3\n";
  for (int h = 1; h < 10; ++h)
    for (int i = 0; i < h; ++i) {
      auto [p, u] = w[i];
      auto [q, v] = w[h];
      Wave r{add(p, q), h == 9 ? add(mul(-dot(q,u),v), mul(-dot(v,u),p))
                                : add(mul(dot(p,v),u), mul(-dot(q,u),v))};
      if (r.u == zero) continue;
      array<Wave, 9> t;
      int k = 0;
      if (h != 9) t[k++] = r;
      for (int j = 0; j < 10; ++j) if (j != i && j != h) t[k++] = w[j];
      if (h == 9) t[k++] = r;
      cout << i << '\t' << h;
      for (int l = 1; l <= 3; ++l) {
        Z x = parity(h == 9 ? i : i+h-1) * eval(l,t);
        sums[l-1] += x;
        cout << '\t' << x;
      }
      cout << '\n';
    }
  assert(sums[0] == 0 && sums[1] == 0 && sums[2] == -8);
  cout << "total\t-\t" << sums[0] << '\t' << sums[1] << '\t' << sums[2] << '\n';
}
