// Small evaluation certificate for one-penta.md. All arrays use residues,
// except the signed five-letter permutations, linear forms and accumulators.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>

#include <vector>
using namespace std;
#ifndef PENTA_PRIME
#define PENTA_PRIME 1009
#endif
constexpr int P = PENTA_PRIME;
static_assert(P == 1009 || P == 1013);
constexpr int N = 12;
int inv[P];
uint64_t rng = 63388919;
uint64_t next_random() {
  rng ^= rng << 13;
  rng ^= rng >> 7;
  rng ^= rng << 17;
  return rng;
}
int pick() { return 1 + next_random() % (P - 1); }
int red(int64_t a) {
  a %= P;
  return a < 0 ? a + P : a;
}
using Pair = array<int, 2>;

using Quad = array<int, 4>;
using Five = array<int, 5>;
using Vec = array<int, 40 * N>;
struct Solver {
  array<Vec, 40 * N> basis{};
  int rank = 0;
  bool add(Vec a) {
    for (int j = 0; j < 40 * N; ++j) {
      int c = red(a[j]);
      if (!c)
        continue;
      if (!basis[j][j]) {
        for (int k = j; k < 40 * N; ++k)
          basis[j][k] = red(a[k] * inv[c]);
        ++rank;
        return true;
      }
      for (int k = j; k < 40 * N; ++k)
        a[k] = red(a[k] - basis[j][k] * c);
    }
    return false;
  }
} solver;
struct Point {
  Five q, z;
  int R[5][5];
};
Point X[N];
int sinc(Five p) {
  int s = 1;
  for (int i = 0; i < 5; ++i)
    for (int j = i + 1; j < 5; ++j) {
      if (p[i] == p[j])
        return 0;
      if (p[i] > p[j])
        s = -s;
    }
  return s;
}
int sign_d[5][5][5], pair_d[5][5][5];
vector<Pair> pairs;
vector<Five> perm;

vector<Quad> qp;
int qi_fast[10000];
int qidx(Quad w) { return w[0] + 10 * w[1] + 100 * w[2] + 1000 * w[3]; }
int d(int j, int c) { return (pairs[j][0] == c) - (pairs[j][1] == c); }
void init() {
  inv[1] = 1;
  for (int i = 2; i < P; ++i) {
    inv[i] = P - P / i * inv[P % i] % P;
    assert(inv[i] * i % P == 1);
  }
  Five v{0, 1, 2, 3, 4};
  do {
    perm.push_back(v);
  } while (next_permutation(v.begin(), v.end()));
  for (int i = 0; i < 5; ++i)
    for (int j = i + 1; j < 5; ++j)
      pairs.push_back({i, j});
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      for (int k = 0; k < 5; ++k) {
        for (int a = 0; a < 10; ++a) {
          int s = sinc({i, j, k, pairs[a][0], pairs[a][1]});
          if (s) {
            sign_d[i][j][k] = s;
            pair_d[i][j][k] = a;
            break;
          }
        }
      }
  for (int a = 0; a < 10; ++a)
    for (int b = a; b < 10; ++b)
      for (int c = b; c < 10; ++c)
        for (int e = c; e < 10; ++e) {
          Quad w{a, b, c, e};
          int i = qp.size();
          qp.push_back(w);
          do {
            qi_fast[qidx(w)] = i;
          } while (next_permutation(w.begin(), w.end()));
        }
  assert(qp.size() == 715);
}
// Q=sum q_i l_i^3, l_0,...,l_3 the four coordinate forms,
// l_4=-sum l_i. Solve for R(l_0,l_1) and R(l_0,l_2) last.
void gen_point(Point &A) {
  auto &[q, z, R] = A;
  for (int i = 0; i < 5; ++i)
    q[i] = pick();
  for (int i = 0; i < 4; ++i)
    z[i] = pick();
  z[4] = 0;
  while (z[1] == z[2])
    z[2] = pick();
  int c = inv[q[4]], e = 0;
  for (int i = 0; i < 4; ++i) {
    R[i][i] = inv[q[i]];
    c = red(c - R[i][i]);
    e = red(e - int64_t(z[i]) * z[i] * R[i][i]);
  }
  c = c * inv[2] % P;
  e = e * inv[2] % P;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j) {
      if (i == 0 && j <= 2)
        continue;
      R[i][j] = R[j][i] = pick();
      c = red(c - R[i][j]);
      e = red(e - int64_t(z[i]) * z[j] * R[i][j]);
    }
  R[0][1] = R[1][0] =
      red((e - int64_t(c) * z[0] * z[2]) * inv[red(z[0] * (z[1] - z[2]))]);
  R[0][2] = R[2][0] = red(c - R[0][1]);
  R[4][4] = inv[q[4]];
  for (int i = 0; i < 4; ++i) {
    int s = 0;
    for (int j = 0; j < 4; ++j)
      s += R[i][j];
    R[i][4] = R[4][i] = red(-s);
  }
  int64_t check = 0;
  for (int i = 0; i < 5; ++i) {
    assert(q[i] * R[i][i] % P == 1);
    int sum = 0;
    for (int j = 0; j < 5; ++j) {
      sum += R[i][j];
      check += int64_t(R[i][j]) * z[i] * z[j];
    }
    assert(red(sum) == 0);
  }
  assert(red(check) == 0);
}
int T[N][715][40];
vector<Pair> xp;
// The first 14 columns at every point are the two trace subspaces.
// T is four times the polarization on the 40 quadratic variations of Q.
void tests() {
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j)
      xp.push_back({i, j});
  for (int v = 0; v < N; ++v) {
    auto &[q, z, R] = X[v];
    gen_point(X[v]);
    for (int i = 0; i < 14; ++i) {
      Vec row{};
      for (int b = 0; b < 4; ++b)
        for (int j = 0; j < 10; ++j) {
          auto [k, l] = xp[j];
          row[40 * v + 10 * b + j] =
              i < 10 ? (i == j) * z[b]
                     : ((k == b && l == i - 10) + (l == b && k == i - 10));
        }
      assert(solver.add(row));
    }
    for (int i = 0; i < 715; ++i) {
      auto w = qp[i];
      for (int j = 0; j < 10; ++j) {
        auto [k, l] = xp[j];
        for (int m = 0; m < 5; ++m) {
          int coeff = 0;
          for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
              if (a != b) {
                int u = d(w[a], k) * d(w[b], l);
                for (int h = 0; h < 4; ++h)
                  if (h != a && h != b)
                    u *= d(w[h], m);
                coeff += u;
              }
          for (int b = 0; b < 4; ++b)
            T[v][i][10 * b + j] += coeff * q[m] * ((m == b) - (m == 4));
        }
      }
      for (int &k : T[v][i])
        k = red(k);
    }
  }
}
using Graph = array<int, 30>;
// Order the 30 cubic slots as four, six triples, four pairs.
// All 10 cubic vertices supply three slots.
Graph graph() {
  Graph g{};
  while (true) {
    for (int i = 0; i < 30; ++i)
      g[i] = i / 3;
    for (int i = 29; i > 0; --i)
      swap(g[i], g[next_random() % (i + 1)]);
    auto good = [&](int start, int n) {
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j)
          if (g[start + i] == g[start + j])
            return false;
      return true;
    };
    bool ok = good(0, 4);
    for (int j = 0; j < 6; ++j)
      ok &= good(4 + 3 * j, 3);
    for (int j = 0; j < 4; ++j)
      ok &= good(22 + 2 * j, 2);
    if (!ok)
      continue;
    int label[10];
    fill_n(label, 10, -1);
    int k = 0;
    for (int &i : g) {
      if (label[i] < 0)
        label[i] = k++;
      i = label[i];
    }
    return g;
  }
}
using Colour = array<int, 10>;
// Colour the first four vertices 0,...,3, then sum over all five-colour
// permutations. The remaining six colours are unrestricted except for
// repetitions within a determinant. Accumulate by the four linear factors
// on the test polynomial; their unordered multisets have size 715.
void evaluate(const Graph &g, int64_t coeff[N][715]) {
  for (int code = 0; code < 15625; ++code) {
    Colour w{0, 1, 2, 3};
    int c = code;
    for (int j = 4; j < 10; ++j) {
      w[j] = c % 5;
      c /= 5;
    }
    bool ok = true;
    for (int i = 4; i < 22; i += 3)
      if (!sign_d[w[g[i]]][w[g[i + 1]]][w[g[i + 2]]]) {
        ok = false;
        break;
      }
    if (!ok)
      continue;
    for (auto &p : perm) {
      int sign = sinc(p);
      int r[6];
      for (int j = 0; j < 6; ++j) {
        int i = 4 + 3 * j, a = p[w[g[i]]], b = p[w[g[i + 1]]],
            c = p[w[g[i + 2]]];
        sign *= sign_d[a][b][c];
        r[j] = pair_d[a][b][c];
      }
      int b = qi_fast[qidx({r[0], r[1], r[2], r[3]})];
      for (int j = 0; j < N; ++j) {
        auto &[q, z, R] = X[j];
        int64_t h = sign;
        for (int i = 0; i < 10; ++i)
          h = h * q[p[w[i]]] % P;
        for (int i = 22; i < 30; i += 2)
          h = h * R[p[w[g[i]]]][p[w[g[i + 1]]]] % P;
        for (int i = 4; i < 6; ++i)
          h = h * (z[pairs[r[i]][0]] - z[pairs[r[i]][1]]) % P;
        coeff[j][b] += h;
      }
    }
  }
}
bool step(Graph &g) {
  int64_t coeff[N][715]{};
  evaluate(g, coeff);
  Vec rhs{};
  for (int j = 0; j < N; ++j)
    for (int t = 0; t < 40; ++t) {
      int64_t h = 0;
      for (int i = 0; i < 715; ++i)
        h += coeff[j][i] * T[j][i][t];
      rhs[40 * j + t] = red(h);
    }
  return solver.add(rhs);
}

// One degree-twelve cubic invariant. The first seven groups have size
// four, followed by four pairs. Colour 5 denotes the marked linear form.
constexpr array<int, 36> gr{0, 1,  2,  3, 4, 5, 1, 6,  4,  7, 8,  1,
                            9, 8,  10, 5, 3, 4, 2, 8,  6,  7, 11, 5,
                            2, 10, 11, 7, 9, 3, 0, 11, 10, 6, 9,  0};
int RR[6][6], D4[6][6][6][6];
vector<int> adj[12], complete[12];
array<int, 12> color;
int64_t RadSum = 0;
void radsearch(int j, int h, int count) {
  if (!h || count > 2 || 12 - j < 2 - count)
    return;
  if (j == 12) {
    RadSum += h;
    return;
  }
  for (int c = 0; c <= 5; ++c) {
    if (c == 5 && count == 2)
      continue;
    bool ok = true;
    for (int k : adj[j])
      if (color[k] == c) {
        ok = false;
        break;
      }
    if (!ok)
      continue;
    color[j] = c;
    int a = h * (c == 5 ? 1 : X[0].q[c]) % P;
    for (int t : complete[j]) {
      if (t >= 28)
        a = a * RR[color[gr[t]]][color[gr[t + 1]]] % P;
      else
        a = a *
            D4[color[gr[t]]][color[gr[t + 1]]][color[gr[t + 2]]]
              [color[gr[t + 3]]] %
            P;
      if (!a)
        break;
    }
    radsearch(j + 1, a, count + (c == 5));
  }
}
int radial() {
  auto &[q, z, R] = X[0];
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j)
      RR[i][j] = R[i][j];
    int h = 0;
    for (int j = 0; j < 4; ++j)
      h += R[i][j] * z[j];
    RR[i][5] = RR[5][i] = red(h);
  }
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      for (int k = 0; k < 6; ++k)
        for (int l = 0; l < 6; ++l) {
          Quad t{i, j, k, l};
          int v = 0;
          Quad perm4{0, 1, 2, 3};
          do {
            int u = sinc({perm4[0], perm4[1], perm4[2], perm4[3], 4});
            for (int h = 0; h < 4; ++h) {
              int c = t[h], m = perm4[h];
              u = u * (c == 5 ? z[m] : (c == m) - (c == 4)) % P;
            }
            v += u;
          } while (next_permutation(perm4.begin(), perm4.end()));
          D4[i][j][k][l] = red(v);
          if (i < 5 && j < 5 && k < 5) {
            auto [a, b] = pairs[pair_d[i][j][k]];
            int h = l == 5 ? z[a] - z[b] : (a == l) - (b == l);
            assert(red(v) == red(sign_d[i][j][k] * h));
          }
        }
  for (int v = 0; v < 12; ++v)
    assert(count(gr.begin(), gr.end(), v) == 3);
  for (int t = 0; t < 36; t += (t < 28 ? 4 : 2)) {
    int n = (t < 28 ? 4 : 2), high = 0;
    for (int j = t; j < t + n; ++j) {
      high = max(high, gr[j]);
      if (n == 4)
        for (int k = t; k < t + n; ++k)
          if (gr[k] < gr[j])
            adj[gr[j]].push_back(gr[k]);
    }
    complete[high].push_back(t);
  }
  radsearch(0, 1, 0);
  return red(2 * RadSum);
}
#ifndef RANK_ONE_SHARED
int main() {
  init();
  tests();
  int start = solver.rank;
  assert(start == 14 * N);
  cout << "prime " << P << " points " << N << " trace_rank " << start << endl;
  for (int i = 1; i <= 220; ++i) {
    auto g = graph();
    step(g);
    assert(solver.rank - start <= 185);
    if (i % 50 == 0 || i == 220)
      cout << "graphs " << i << " rank_gain " << solver.rank - start << endl;
  }
  assert(solver.rank - start == 185);
  int s = radial();
  cout << "radial_second_derivative " << s << endl;
  assert(s != 0);
}
#endif
