// Positive monomial transfer by one- and two-edge paths, with one intermediate
// level.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using I = long long;
using Z = __int128;
constexpr I one(int i) { return 1LL << (4 * i); }
constexpr int digit(I x, int i) { return (x >> (4 * i)) & 15; }
constexpr int q[13] = {1, 0, 2, 5, 6, 3, 4, 8, 7, 10, 9, 11, 12};
I swapped(I x) {
  I v = 0;
  for (int i = 0; i < 13; i++)
    v += digit(x, i) * one(q[i]);
  return v;
}
struct Term {
  I e, c;
  bool operator<(Term v) const { return e < v.e; }
};
int E[13][2] = {{4, 0}, {4, 1}, {4, 2}, {4, 0}, {4, 2}, {4, 1}, {4, 2},
                {0, 2}, {1, 2}, {0, 3}, {1, 3}, {2, 3}, {4, 3}};
int kernel, down[13], up[13];
vector<Term> U;
vector<array<int, 3>> ways;
I canonical(I x) { return kernel ? x : min(x, swapped(x)); }
void init() {
  for (int i = 3; i <= 6; i++) {
    down[i] = -3;
    up[i] = 0;
  }
  for (int i = 7; i <= 8; i++) {
    down[i] = 0;
    up[i] = 3;
  }
  if (kernel) {
    down[5] = down[6] = -1;
    up[5] = up[6] = 3;
    down[8] = -3;
    up[8] = 1;
  }
  bool adjacent[5][13]{};
  for (int i = 0; i < 13; i++)
    adjacent[E[i][0]][i] = adjacent[E[i][1]][i] = true;
  for (int i = 0; i < 13; i++) {
    int a = E[i][0], b = E[i][1];
    for (int j = 0; j < 13; j++)
      if (j != i && adjacent[a][j]) {
        int k = E[j][0] + E[j][1] - a;
        if (k == b) {
          ways.push_back({i, j, -1});
          continue;
        }
        for (int l = 0; l < 13; l++)
          if (adjacent[k][l] && adjacent[b][l])
            ways.push_back({i, j, l});
      }
  }
}
void read(char m) {
  U.reserve(kernel ? 2700000 : 8900000);
  for (int j = kernel; j < 2; j++) {
    FILE *f =
        fopen(("chord" + string(1, m) + char('0' + j) + ".bin").c_str(), "rb");
    assert(f);
    unsigned char e[13];
    long long c;
    while (fread(e, 13, 1, f) == 1) {
      assert(fread(&c, 8, 1, f) == 1);
      I z = 0;
      assert(c > -(1LL << 52) && c < (1LL << 52));
      for (int i = 0; i < 13; i++) {
        assert(e[i] < 14);
        z += (I)e[i] << (4 * i);
      }
      if (j == kernel)
        U.push_back({canonical(z), c});
      else
        for (int k : {5, 6})
          U.push_back({canonical(z + one(k)), 3 * c});
    }
    fclose(f);
  }
  sort(U.begin(), U.end());
  I cp = 0, g = 0;
  Z full = 0;
  for (auto t : U)
    full += abs(t.c);
  assert(full < (Z(1) << 62));
  for (size_t i = 0; i < U.size();) {
    size_t j = i;
    I v = 0;
    while (j < U.size() && U[j].e == U[i].e)
      v += U[j++].c;
    if (v) {
      assert(abs(v) < (1LL << 54));
      U[cp++] = {U[i].e, v};
      g = gcd(g, v);
    }
    i = j;
  }
  U.resize(cp);
  U.shrink_to_fit();
  cerr << "count " << cp << " gcd " << g << endl;
}
struct Buck {
  vector<int> idx;
  unsigned hash(I x) { return ((x * 0x8f708f8b5b1596ffULL) >> 41); }
  int loc(I x) {
    int i = hash(x);
    while (idx[i] >= 0 && U[idx[i]].e != x)
      i = (i + 1) & ((1 << 23) - 1);
    return i;
  }
  void build() {
    assert(U.size() < (1 << 23));
    idx.assign(1 << 23, -1);
    for (int i = 0; i < (int)U.size(); i++)
      idx[loc(U[i].e)] = i;
  }
  int get(I x) { return idx[loc(x)]; }
} B;
void run(char m) {
  B.build();
  I cc = 0, nc = 0, cp = 0, nn = 0, cn = 0, done = 0;
  vector<pair<I, int>> order;
  for (int i = 0; i < (int)U.size(); i++) {
    auto [x, c] = U[i];
    if (c > 0)
      order.push_back({-c, i});
  }
  sort(order.begin(), order.end());
  for (auto [cv, i] : order) {
    auto [e, c] = U[i];
    cp += c;
    while (c > 0) {
      I score = 0, score_d = 1;
      int best = -1, b1 = -1, b2 = -1;
      I n1, n2, d1, d2;
      int j0 = 0;
      for (auto [f, a, b] : ways) {
        int z = digit(e, f), x = digit(e, a), y = b < 0 ? 1 : digit(e, b);
        int den = 2 * z + 2 + down[f];
        if (!x || !y || den <= 0)
          continue;
        assert(z < 15);
        int g1 = B.get(canonical(e + one(f) - one(a)));
        if (g1 < 0 || U[g1].c >= 0)
          continue;
        int g2 = b < 0 ? -1 : B.get(canonical(e + one(f) - one(b)));
        if (b >= 0 && (g2 < 0 || U[g2].c >= 0))
          continue;
        I N1 = 2 * x + up[a], N2 = b < 0 ? 0 : 2 * y + up[b];
        I d = den;
        if (g1 == g2)
          N1 += N2, N2 = 0, g2 = -1;
        I sc = -U[g1].c * d, div = N1;
        if (g2 >= 0 && Z(-U[g2].c) * d * div < Z(sc) * N2) {
          sc = -U[g2].c * d;
          div = N2;
        }
        if (Z(sc) * score_d > Z(score) * div) {
          score = sc;
          score_d = div;
          best = j0;
          b1 = g1;
          b2 = g2;
          n1 = N1;
          n2 = N2;
          d1 = d;
          d2 = d;
        }
        j0++;
      }
      if (best < 0)
        break;
      I cnt = min(c, -U[b1].c * d1 / n1);
      if (b2 >= 0)
        cnt = min(cnt, -U[b2].c * d2 / n2);
      if (!cnt)
        break;
      U[b1].c += (cnt * n1 + d1 - 1) / d1;
      if (b2 >= 0)
        U[b2].c += (cnt * n2 + d2 - 1) / d2;
      c -= cnt;
      done++;
    }
    U[i].c = c;
  }
  for (auto t : U) {
    if (t.c < 0)
      nn++;
    if (t.c > 0)
      nc++;
  }
  cout << order.size() << " " << nc << " " << nn << " " << done << " ";
}
// Additional exchanges using one intermediate level.
struct Uses {
  int n = 0, node[4];
  I weight[4];
  I den = 1;
  I cap() const {
    I c = (1LL << 60);
    for (int i = 0; i < n; i++)
      c = I(min(Z(c), -Z(U[node[i]].c) * den / weight[i]));
    return c;
  }
  void add(int id, I w) {
    for (int i = 0; i < n; i++)
      if (node[i] == id) {
        weight[i] += w;
        return;
      }
    assert(n < 4);
    node[n] = id;
    weight[n++] = w;
  }
  static Uses join(const Uses &a, const Uses &b, int x, int y, int z) {
    Uses out;
    out.den = z * a.den * b.den;
    for (int i = 0; i < a.n; i++)
      out.add(a.node[i], a.weight[i] * x * b.den);
    for (int i = 0; i < b.n; i++)
      out.add(b.node[i], b.weight[i] * y * a.den);
    return out;
  }
};
Uses direct(I e) {
  int a = B.get(e);
  Uses out;
  if (a >= 0 && U[a].c < 0)
    out.add(a, 1);
  return out;
}
template <bool descend> Uses path(I e, I goal) {
  Uses picked;
  I best = 0;
  Uses memo[13][13];
  bool seen[13][13]{};
  auto next = [&](int f, int a, I target) -> Uses {
    if (!seen[f][a]) {
      I t = canonical(e + one(f) - one(a));
      auto v = direct(t);
      if constexpr (descend)
        if (!v.n)
          v = path<false>(t, target);
      memo[f][a] = v;
      seen[f][a] = true;
    }
    return memo[f][a];
  };
  for (auto [f, a, b] : ways) {
    int z = digit(e, f), x = digit(e, a), y = b < 0 ? 1 : digit(e, b);
    int den = 2 * z + 2 + down[f];
    if (!x || !y || den <= 0 || 2 * z + 2 + up[f] >= 15)
      continue;
    auto first = next(f, a, goal);
    if (!first.n)
      continue;
    int x0 = 2 * x + up[a], y0 = b < 0 ? 0 : 2 * y + up[b];
    if (Z(first.cap()) * den <= Z(best) * x0)
      continue;
    Uses second;
    if (b >= 0) {
      second = next(f, b, goal);
      if (!second.n)
        continue;
    }
    auto v = Uses::join(first, second, x0, y0, den);
    if (v.cap() > best) {
      picked = v;
      best = v.cap();
    }
    if (best >= goal)
      return picked;
  }
  return picked;
}
void more(char m) {
  B.build();
  I cc = 0, nn = 0;
  int nc = 0, np = 0, done = 0;
  for (int i = 0; i < U.size(); i++) {
    auto [e, c] = U[i];
    if (c <= 0)
      continue;
    np++;
    while (c > 0) {
      auto v = path<true>(e, c);
      if (!v.n)
        break;
      I t = min(c, v.cap());
      assert(t > 0);
      c -= t;
      done++;
      for (int j = 0; j < v.n; j++) {
        auto &x = U[v.node[j]].c;
        x += I((Z(t) * v.weight[j] + v.den - 1) / v.den);
        assert(x <= 0);
      }
    }
    U[i].c = c;
    if (c > 0)
      nc++, cc += c;
  }
  FILE *f = fopen(
      ("later" + string(1, m) + char('0' + kernel) + ".bin").c_str(), "wb");
  for (auto t : U) {
    if (t.c < 0)
      nn -= t.c;
    if (t.c)
      assert(fwrite(&t, sizeof(t), 1, f) == 1);
  }
  assert(fclose(f) == 0);
  cout << done << " " << nc << " " << cc << " " << nn << endl;
  cerr << m << " " << kernel << " additional transfers " << done
       << " positives " << nc << "/" << np << " mass " << cc << " vs " << nn
       << endl;
}

int main(int argc, char **argv) {
  assert(argc == 3);
  kernel = atoi(argv[2]);
  char m = argv[1][0];
  assert((kernel == 0 || kernel == 1) && (m == '1' || m == '2'));
  init();
  read(m);
  run(m);
  more(m);
}
