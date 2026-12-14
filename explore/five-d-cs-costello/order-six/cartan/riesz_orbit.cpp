// Exact expansion of a polynomial in grounded diagonal entries, grouped by row
// powers.
#include "riesz.cpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <vector>
using namespace std;
using I = int64_t;
using V = array<int, 6>;
using E = pair<int, int>;
vector<E> edges;
int n;
struct Perm {
  V v;
  int e[11];
};
vector<Perm> group;
struct Term {
  I h, c;
};
map<V, vector<Term>> heads;
set<V> sectors;
int binom(int n, int k) {
  int v = 1;
  for (int i = 0; i < k; i++)
    v = v * (n - i) / (i + 1);
  return v;
}
V image(const V &r, const Perm &g) {
  V out;
  for (int i = 0; i < 6; i++)
    out[g.v[i]] = r[i];
  return out;
}
V canonical(V v) {
  V m = v;
  for (auto &g : group)
    m = min(m, image(v, g));
  return m;
}
void sub(V &r, const V &v, int i) {
  if (i == 6) {
    sectors.insert(canonical(r));
    return;
  }
  for (r[i] = 0; r[i] <= v[i]; r[i]++)
    sub(r, v, i + 1);
}
I step(int j) { return I(1) << (5 * j); }
I permute(I h, const Perm &g) {
  I x = 0;
  for (int i = 0; i < n; i++)
    x += ((h >> (5 * i)) & 31) * step(g.e[i]);
  return x;
}
void permutations() {
  Perm g = {{0, 1, 2, 3, 4, 5}, {}};
  do {
    bool all = true;
    for (int i = 0; i < n; i++) {
      auto [a, b] = edges[i];
      E u = minmax(g.v[a], g.v[b]);
      g.e[i] = int(find(edges.begin(), edges.end(), u) - edges.begin());
      if (g.e[i] == n) {
        all = false;
        break;
      }
    }
    if (all)
      group.push_back(g);
  } while (next_permutation(g.v.begin(), g.v.end()));
  assert(!group.empty());
}
void init() {
  permutations();
  int x[18];
  __int128 abs_total = 0;
  while (fread(x, (n + 7) * sizeof(int), 1, stdin) == 1) {
    assert(accumulate(x, x + n + 6, 0) == 27 - n);
    I h = 0;
    V d;
    __int128 c = abs(I(x[n + 6]));
    for (int i = 0; i < 6; i++) {
      d[i] = x[n + i];
      assert(d[i] >= 0 && d[i] <= 4);
      int n = 1;
      for (auto [a, b] : edges)
        n += i == a || i == b;
      for (int j = 0; j < d[i]; j++)
        c *= n;
    }
    abs_total += c;
    for (int i = 0; i < n; i++) {
      auto [a, b] = edges[i];
      assert(0 <= x[i] && x[i] + d[a] + d[b] <= 31);
      h += x[i] * step(i);
    }
    heads[d].push_back({h, x[n + 6]});
  }
  assert(0 < abs_total && abs_total < (I(1) << 61));
  printf("%zu %ld ", group.size(), long(abs_total));
  V r;
  for (auto &[v, t] : heads)
    sub(r, v, 0);
}
constexpr unsigned cap = 1 << 23;
Term table[cap];
vector<unsigned> ids;
void add(I h, I c) {
  unsigned i = (h * 0x8f708f8b5b1596ffULL) >> 41;
  while (table[i].h != h + 1 && table[i].h)
    i = (i + 1) & (cap - 1);
  if (!table[i].h) {
    table[i].h = h + 1;
    assert(ids.size() + 1 < cap);
    ids.push_back(i);
  }
  table[i].c += c;
}

struct Node {
  int child[5] = {};
  const vector<Term> *terms = nullptr;
};
vector<Node> trie(1);
vector<I> incident[6];
void precompute() {
  for (auto &[d, v] : heads) {
    int j = 0;
    for (int k : d) {
      if (!trie[j].child[k]) {
        trie[j].child[k] = int(trie.size());
        trie.emplace_back();
      }
      j = trie[j].child[k];
    }
    trie[j].terms = &v;
  }
  for (int j = 0; j < n; j++) {
    auto [a, b] = edges[j];
    incident[a].push_back(step(j));
    incident[b].push_back(step(j));
  }
}
using Sum = vector<Term>;
void extract(Sum &a) {
  a.clear();
  for (auto i : ids) {
    auto &v = table[i];
    if (v.c)
      a.push_back({v.h - 1, v.c});
    v = {};
  }
  ids.clear();
}
Sum horner(int node, int i, const V &b) {
  if (i == 6)
    return *trie[node].terms;
  Sum acc;
  for (int k = 4; k >= b[i]; --k) {
    Sum part;
    int c = trie[node].child[k];
    if (c)
      part = horner(c, i + 1, b);
    I m = binom(k, b[i]);
    if (acc.empty()) {
      acc.swap(part);
      if (m != 1)
        for (auto &t : acc)
          t.c *= m;
      continue;
    }
    for (auto t : acc)
      for (auto e : incident[i])
        add(t.h + e, t.c);
    for (auto t : part)
      add(t.h, m * t.c);
    extract(acc);
  }
  return acc;
}
template <class Visitor> void collect(Visitor emit) {
  I pos = 0, neg = 0, pw = 0, nw = 0;
  int no = 0;
  for (V r : sectors) {
    set<V> used;
    vector<Perm> stabilizer;
    for (auto &g : group)
      if (image(r, g) == r)
        stabilizer.push_back(g);
    Sum output;
    for (auto &g : group) {
      V b;
      for (int i = 0; i < 6; i++)
        b[i] = r[g.v[i]];
      assert(image(b, g) == r);
      if (!used.insert(b).second)
        continue;

      auto f = horner(0, 0, b);
      for (auto t : f)
        add(permute(t.h, g), t.c);
      for (auto t : output)
        add(t.h, t.c);
      extract(output);
    }
    for (auto t : output)
      add(t.h, t.c);
    size_t before = ids.size();
    for (size_t i = 0; i < before; i++) {
      unsigned j = ids[i];
      auto &v = table[j];
      if (!v.c)
        continue;
      I h = v.h - 1, b = h;
      for (auto &g : stabilizer)
        b = min(b, permute(h, g));
      if (h != b) {
        add(b, v.c);
        v.c = 0;
      }
    }
    for (unsigned j : ids) {
      auto &v = table[j];
      if (v.c)
        emit(r, v.h - 1, v.c);
      if (v.c > 0) {
        pos++;
        pw += v.c;
      }
      if (v.c < 0) {
        neg++;
        nw -= v.c;
      }
      v = {0, 0};
    }
    no++;
    if (no % 100 == 1)
      fprintf(stderr,
              "%d / %zu, ids %zu positive %ld negative %ld values %ld %ld\n",
              no, sectors.size(), ids.size(), pos, neg, pw, nw);
    ids.clear();
  }
  fprintf(stderr, "total %ld %ld %ld %ld\n", pos, neg, pw, nw);
#ifndef MERGED
  printf("%ld %ld %ld %ld ", pos, neg, pw, nw);
#endif
}
#ifndef MERGED
int main(int argc, char **argv) {
  assert(argc >= 3);
  riesz::init(argv[1]);
  n = argc - 2;
  assert(9 <= n && n <= 11);
  for (int i = 2; i < argc; i++) {
    int t = atoi(argv[i]);
    assert(0 <= t / 10 && t / 10 < t % 10 && t % 10 < 6);
    edges.emplace_back(t / 10, t % 10);
  }
  assert(is_sorted(edges.begin(), edges.end()));
  assert(adjacent_find(edges.begin(), edges.end()) == edges.end());
  init();
  precompute();
  collect([](V r, I h, I c) {
    if (c > 0) {
      riesz::Matrix L = {};
      for (int i = 0; i < n; i++) {
        auto [a, b] = edges[i];
        int w = ((h) >> (5 * i)) & 31;
        L[a][b] = L[b][a] = (w + 1) * riesz::scale;
      }
      for (int i = 0; i < 6; i++)
        L[i][6] = L[6][i] = (r[i] + 3) * riesz::scale;
      if (!riesz::add(L, c)) {
        fprintf(stderr, "failed %ld %ld\n", h, c);
        abort();
      }
    }
  });
  riesz::report();
  return 0;
}
#endif
