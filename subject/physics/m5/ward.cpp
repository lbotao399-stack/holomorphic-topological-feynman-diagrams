// Exact interpolation check on every type and polarization of five waves.
// Input format in currents.md. Compile without NDEBUG, with -ftrapv.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Z = int64_t;
using V = array<Z, 3>;
using S = array<Z, 2>;
using W = array<int, 4>;
template <size_t N> array<Z, N> times(Z c, array<Z, N> a) {
  for (auto &x : a)
    x *= c;
  return a;
}
V add(V a, V b) {
  for (int i = 0; i < 3; ++i)
    a[i] += b[i];
  return a;
}
V cross(V a, V b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}
Z dot(V a, V b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V comm(V a, V b) {
  return {a[1] * b[2] - b[1] * a[2], 2 * (a[0] * b[1] - b[0] * a[1]),
          2 * (a[2] * b[0] - b[2] * a[0])};
}
Z trace(V a, V b) { return 2 * a[0] * b[0] + a[1] * b[2] + a[2] * b[1]; }
S act(V a, S u) {
  return {a[0] * u[0] + a[1] * u[1], a[2] * u[0] - a[0] * u[1]};
}
Z eps(S a, S b) { return a[0] * b[1] - a[1] * b[0]; }
V sym(S a, S b) {
  return {-a[0] * b[1] - a[1] * b[0], 2 * a[0] * b[0], -2 * a[1] * b[1]};
}

enum Type { X, A, O };
struct Wave {
  Type kind;
  V p, v;
  S u;
};
struct Term {
  W pairing{};
  array<V, 3> wedges{};
  S c;
};
struct Block {
  int x, a, o;
  vector<Term> terms;
  vector<pair<W, int>> permutations;
};
array<array<Block, 5>, 5> table;
void read_table() {
  string types, links, detlist;
  Z h, k;
  int words = 0;
  while (cin >> types >> links >> detlist >> h >> k) {
    if (types.size() != 4)
      continue;
    ++words;
    int x = count(types.begin(), types.end(), 'X'),
        a = count(types.begin(), types.end(), 'A'), o = 4 - x - a;
    auto &B = table[x][a];
    if (B.permutations.empty()) {
      B.x = x;
      B.a = a;
      B.o = o;
      W p{0, 1, 2, 3};
      do {
        bool ok = true;
        int s = 1;
        for (int i = 0; i < 4; ++i) {
          if (types[i] != types[p[i]])
            ok = false;
          if (types[i] != 'O')
            for (int j = 0; j < i; ++j)
              if (p[j] > p[i])
                s = -s;
        }
        if (ok)
          B.permutations.emplace_back(p, s);
      } while (next_permutation(p.begin(), p.end()));
    }
    if (h == 0 && k == 0)
      continue;
    Term t{};
    t.c = {h, k};
    for (int i = 0; i < x; ++i)
      t.pairing[i] = links.at(i) - '0';
    for (int i = 0; i < 1 + o / 2; ++i)
      for (int j = 0; j < 3; ++j)
        t.wedges[i][j] = detlist.at(4 * i + j) - '0';
    B.terms.push_back(t);
  }
  assert(cin.eof() && words == 57);
}

using Four = array<Wave, 4>;
Z spin(const Block &B, const Four &w, const W &p) {
  if (B.o == 4)
    return eps(w[p[0]].u, w[p[1]].u) * eps(w[p[2]].u, w[p[3]].u);
  if (B.o == 2) {
    S v = w[p[3]].u;
    for (int j = 1; j >= B.x; --j)
      v = act(w[p[j]].v, v);
    return eps(w[p[2]].u, v);
  }
  if (B.a == 4)
    return trace(w[p[0]].v, w[p[1]].v) * trace(w[p[2]].v, w[p[3]].v);
  if (B.a == 2)
    return trace(w[p[2]].v, w[p[3]].v);
  assert(!B.a);
  return 1;
}
S evaluate(const Four &w) {
  int x = 0, a = 0;
  for (auto &l : w) {
    x += l.kind == X;
    a += l.kind == A;
    if (l.v == V{} || (l.kind == O && l.u == S{}))
      return {};
  }
  auto &B = table[x][a];
  S res{};
  for (auto &[p, s] : B.permutations) {
    Z scale = s * spin(B, w, p);
    if (!scale)
      continue;
    array<V, 8> lower;
    for (int i = 0; i < 4; ++i)
      lower[i] = w[p[i]].p;
    for (int i = 0; i < B.o; ++i)
      lower[4 + i] = w[p[x + a + i]].v;
    for (auto &t : B.terms) {
      Z b = scale;
      for (int i = 0; i < x && b; ++i)
        b *= dot(w[p[i]].v, lower[t.pairing[i]]);
      for (int i = 0; i < 1 + B.o / 2 && b; ++i) {
        auto d = t.wedges[i];
        b *= dot(lower[d[0]], cross(lower[d[1]], lower[d[2]]));
      }
      for (int i = 0; i < 2; ++i)
        res[i] += b * t.c[i];
    }
  }
  return res;
}

template <class Apply> void bracket(Wave l, Wave r, Apply use) {
  // Double every bracket to stay integral.
  V p = add(l.p, r.p);
  if (l.kind == X) {
    Z g = 2 * dot(l.v, r.p);
    if (r.kind == X)
      use({X, p, add(times(g, r.v), times(-2 * dot(r.v, l.p), l.v)), {}});
    if (r.kind == A)
      use({A, p, times(g, r.v), {}});
    if (r.kind == O)
      use({O, p,
           add(times(g - dot(l.p, l.v), r.v), times(2 * dot(l.v, r.v), l.p)),
           r.u});
  } else if (l.kind == A) {
    if (r.kind == A)
      use({A, p, times(2, comm(l.v, r.v)), {}});
    else
      use({O, p, r.v, times(2, act(l.v, r.u))});
  } else {
    V v = cross(l.v, r.v);
    use({X, p, times(-2 * eps(l.u, r.u), v), {}});
    use({A, p, times(dot(r.p, v) - dot(l.p, v), sym(l.u, r.u)), {}});
  }
}

using Five = array<Wave, 5>;
struct Test {
  Five w;
  Z tested = 0;
  S nonzero{};
  void differential() {
    ++tested;
    S result{};
    for (int i = 0; i < 5; ++i)
      for (int j = i + 1; j < 5; ++j) {
        int s = 1;
        Four t{};
        int k = 0;
        for (int l = 0; l < 5; ++l)
          if (l != i && l != j) {
            if (l < i && (w[l].kind != O || w[i].kind != O))
              s = -s;
            if (l < j && (w[l].kind != O || w[j].kind != O))
              s = -s;
            t[k++] = w[l];
          }
        bracket(w[i], w[j], [&](Wave b) {
          int f = s;
          Four y = t;
          int l = 0;
          while (l < 3 && y[l].kind < b.kind) {
            ++l;
            f = -f;
          }
          for (int a = 3; a > l; --a)
            y[a] = y[a - 1];
          y[l] = b;
          S value = evaluate(y);
          for (int h = 0; h < 2; ++h) {
            nonzero[h] += value[h] != 0;
            result[h] += f * value[h];
          }
        });
      }
    assert(result == S{});
  }
  void polarize(int i, int weight) {
    if (i == 5) {
      if (!weight)
        differential();
      return;
    }
    for (int j = 0; j < 3; ++j) {
      w[i].v = {};
      w[i].v[j] = 1;
      if (w[i].kind == O) {
        for (int k = 0; k < 2; ++k) {
          w[i].u = {};
          w[i].u[k] = 1;
          polarize(i + 1, weight + 1 - 2 * k);
        }
      } else {
        int z = w[i].kind == A ? array<int, 3>{0, 2, -2}[j] : 0;
        polarize(i + 1, weight + z);
      }
    }
  }
  void run(int x, int a, int o) {
    for (int i = 0; i < 5; ++i)
      w[i].kind = i < x ? X : i < x + a ? A : O;
    for (int i = 0; i < 3; ++i)
      w[i].p[i] = 1;
    int d = 3 + x + o / 2;
    for (int i = 0; i <= d; ++i)
      for (int j = 0; j <= d - i; ++j)
        for (int k = 0; k <= d - i - j; ++k) {
          w[3].p = {i, j, k};
          w[4].p = {-i - 1, -j - 1, -k - 1};
          polarize(0, 0);
        }
    cout << x << ' ' << a << ' ' << o << " tested " << tested
         << " nonzero insertions " << nonzero[0] << ' ' << nonzero[1] << '\n'
         << flush;
  }
};
int main() {
  read_table();
  Z total = 0;
  for (int o = 0; o <= 4; o += 2)
    for (int x = 0; x <= 5 - o; ++x) {
      Test t{};
      t.run(x, 5 - x - o, o);
      total += t.tested;
    }
  cout << "All " << total
       << " polarized evaluations vanish for both columns.\n";
}
