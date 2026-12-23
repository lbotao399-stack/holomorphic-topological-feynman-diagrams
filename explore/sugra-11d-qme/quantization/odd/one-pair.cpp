#define RANK_ONE_LAST_SHARED
#include "one-last.cpp"
#ifdef RANK_ONE_PAIR_SHARED
constexpr int samples = 20;
#else
constexpr int samples = 16;
#endif
constexpr int modes = 35;
constexpr int fixedCount = 2401 + 49 + 7, dynCount = 343 + 7 + 2;
int scalars[samples][fixedCount], delta[samples][dynCount][120];
int matrix[samples][modes][40], tracefree[samples][modes][26];
Point pts2[samples];
vector<Quad> tests2;
int monindex[4][4][4][4];
// The tables hold fixed determinants and R pairs, plus those containing
// a variable first input. Colours 5 and 6 are the second input and z.
int dd(int a, int b, int c, int d) { return 343 * a + 49 * b + 7 * c + d; }
int val(int a, int b, int c) { return 49 * a + 7 * b + c; }
int rr(int a, int b) { return 2401 + 7 * a + b; }
int fr(int a) { return 2450 + a; }
void cb_setup() {
  init();
  setup_f1();
  int pair[4][4]{};
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j) {
      pair[i][j] = pair[j][i] = xp.size();
      xp.push_back({i, j});
    }
  for (int i = 0; i < 4; ++i) {
    Quad w{};
    w[i] = 1;
    tests2.push_back(w);
  }
  // A homogeneous basis evaluated on affine simplex points.
  for (int i = 0; i <= 4; ++i)
    for (int j = 0; j <= 4 - i; ++j)
      for (int k = 0; k <= 4 - i - j; ++k) {
        Quad w{i, j, k, 4 - i - j - k};
        if (i == 4 || j == 4 || k == 4 || w[3] == 4)
          continue;
        tests2.push_back(w);
      }
  assert(tests2.size() == modes);
  int a[modes][2 * modes]{};
  int h = 0;
  // The row indexed by a test form is its fourth tensor power in
  // ordinary symmetric monomials, including multinomial coefficients.
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j)
      for (int k = j; k < 4; ++k)
        for (int m = k; m < 4; ++m) {
          Quad w{i, j, k, m};
          do {
            monindex[w[0]][w[1]][w[2]][w[3]] = h;
            for (int t = 0; t < modes; ++t) {
              auto l = tests2[t];
              a[t][h] += l[i] * l[j] * l[k] * l[m];
            }
          } while (next_permutation(w.begin(), w.end()));
          ++h;
        }
  assert(h == modes);
  for (int i = 0; i < modes; ++i)
    a[i][i + modes] = 1;
  for (int j = 0; j < modes; ++j) {
    int k = j;
    while (k < modes && !a[k][j])
      k++;
    assert(k < modes);
    swap(a[k], a[j]);
    int v = inv[a[j][j]];
    for (int &x : a[j])
      x = red(x * v);
    for (int i = 0; i < modes; ++i)
      if (i != j) {
        int t = a[i][j];
        for (int l = 0; l < 2 * modes; ++l)
          a[i][l] = red(a[i][l] - t * a[j][l]);
      }
  }
  for (int j = 0; j < samples; ++j) {
    gen_point(pts2[j]);
    auto &[q, z, R] = pts2[j];
    Quad w[7]{};
    for (int i = 0; i < 4; ++i)
      w[i][i] = 1, w[4][i] = P - 1, w[5][i] = pick(), w[6][i] = z[i];
    auto &sc = scalars[j];
    auto &dl = delta[j];
    auto func = [&](Quad x) { return red(z[3] * x[0] - z[0] * x[3]); };
    auto dot = [&](Quad x, Quad y) {
      int64_t h = 0;
      for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 4; ++k)
          h += int64_t(x[i]) * y[k] * R[i][k];
      return red(h);
    };
    for (int i = 0; i < 7; ++i) {
      sc[fr(i)] = func(w[i]);
      for (int k = 0; k < 7; ++k)
        sc[rr(i, k)] = dot(w[i], w[k]);
      for (int t = 0; t < modes; ++t)
        dl[343 + i][t] = dot(tests2[t], w[i]);
    }
    for (int t = 0; t < modes; ++t)
      dl[350][t] = dot(tests2[t], tests2[t]), dl[351][t] = func(tests2[t]);
    for (int i = 0; i < 7; ++i)
      for (int k = 0; k < 7; ++k)
        for (int l = 0; l < 7; ++l) {
          int co[4]{};
          for (auto p : perm)
            if (p[4] == 4) {
              co[p[3]] +=
                  sinc(p) * w[i][p[0]] * w[k][p[1]] % P * w[l][p[2]] % P;
            }
          auto det = [&](Quad v) {
            int out = 0;
            for (int b = 0; b < 4; ++b)
              out += co[b] * v[b];
            return red(out);
          };
          for (int t = 0; t < modes; ++t)
            dl[val(i, k, l)][t] = det(tests2[t]);
          for (int t = 0; t < 7; ++t)
            sc[dd(i, k, l, t)] = det(w[t]);
        }
    // Polarize the first slot against ZQ on 40 raw quadratic fields.
    // The last 26 rows after removing both traces use one-double.md.
    for (int t = 0; t < modes; ++t) {
      int tang[4][10]{};
      for (int i = 0; i < 10; ++i) {
        auto [k, l] = xp[i];
        int v[4]{};
        for (int m = 0; m < 5; ++m) {
          int c = 0;
          for (int b = 0; b < 4; ++b)
            for (int e = 0; e < 4; ++e)
              c += w[m][b] * w[m][e] % P * a[monindex[k][l][b][e]][t + modes] %
                   P;
          for (int b = 0; b < 4; ++b)
            v[b] = red(v[b] + 3 * q[m] % P * w[m][b] % P * c);
        }
        for (int b = 0; b < 4; ++b) {
          matrix[j][t][10 * b + i] = v[b];
          tang[b][i] = red(v[b] - int64_t(z[b]) * inv[z[0]] * v[0]);
        }
      }
      int div[4]{};
      for (int c = 1; c < 4; ++c)
        div[c] = red(tang[1][pair[1][c]] * inv[1 + (c == 1)]);
      div[0] = red(tang[1][pair[1][0]] + int64_t(z[1]) * inv[z[0]] * div[1]);
      int r = 0;
      for (int c = 1; c < 4; ++c)
        for (int k = 0; k < 10; ++k) {
          auto [u, v] = xp[k];
          if (c == 1 && (u == 1 || v == 1))
            continue;
          int64_t h = tang[c][k] - (u == c) * div[v] - (v == c) * div[u];
          h += int64_t(z[c]) * inv[z[0]] *
               ((u == 0) * div[v] + (v == 0) * div[u]);
          tracefree[j][t][r++] = red(h);
        }
      assert(r == 26);
    }
  }
}
// The first three cubic vertices occupy three positions in the
// first determinant. Fill the rest, then reject internal duplicates.
constexpr int markA = 10, markB = 11, markZ = 12;
struct Pattern {
  int cubes, n, m, pairs, f, z, det;
  bool sym;
};
using Word = array<int, 36>;
Word graph_word(Pattern pat) {
  auto [cubes, n, m, pairs, f, z, det, sym] = pat;
  assert(3 * cubes + n + m + z == 4 * det + 2 * pairs + f);
  Word g{};
  int len = 4 * det + 2 * pairs + f;
  while (true) {
    int b = 0;
    for (int i = 0; i < 3; ++i)
      g[b++] = i;
    for (int i = 0; i < cubes; ++i)
      for (int j = (i < 3); j < 3; ++j)
        g[b++] = i;
    for (int i = 0; i < n; ++i)
      g[b++] = markA;
    for (int i = 0; i < m; ++i)
      g[b++] = markB;
    for (int i = 0; i < z; ++i)
      g[b++] = markZ;
    for (int i = len - 1; i > 3; --i)
      swap(g[i], g[3 + next_random() % (i - 2)]);
    bool ok = true;
    for (int i = 0; i < 4 * det; i += 4)
      for (int j = i; j < i + 4; ++j)
        for (int k = i; k < j; ++k)
          if (g[j] == g[k])
            ok = false;
    for (int i = 4 * det; i < 4 * det + 2 * pairs; i += 2)
      if (g[i] == g[i + 1] && (g[i] < markA || g[i] == markZ))
        ok = false;
    if (f && g[len - 1] == markZ)
      ok = false;
    if (ok)
      return g;
  }
}
// Enumerate the five colours for each cubic, pruning only determinant
// repetitions. A leg of the chosen input moves to the end of its
// determinant with its sign. The other input stays fixed.
int64_t accum[samples][120]{};
template <int nj, int nv> void compute(Pattern pat, Word g, int chosen) {
  auto [cubes, n, m, pairs, f, z, det, sym] = pat;
  int prev[10]{}, seq[8][4]{}, active[8]{}, sgn = 1;
  for (int k = 0; k < det; ++k) {
    int l = 0;
    for (int i = 0; i < 4; ++i) {
      int x = g[4 * k + i];
      if (x == chosen) {
        if (i % 2 == 0)
          sgn = -sgn;
        active[k] = 1;
        continue;
      }
      seq[k][l++] = x;
      for (int j = 0; j < 4; ++j) {
        int y = g[4 * k + j];
        if (x < cubes && y < x)
          prev[x] |= 1 << y;
      }
    }
  }
  int cl[13]{};
  cl[markA] = cl[markB] = 5;
  cl[markZ] = 6;
  auto solve = [&](auto &self, int idx) -> void {
    if (idx < cubes) {
      int mask = 0;
      for (int j = 0; j < idx; ++j)
        if (prev[idx] & (1 << j))
          mask |= 1 << cl[j];
      for (int i = 0; i < 5; ++i)
        if (!(mask & (1 << i))) {
          cl[idx] = i;
          self(self, idx + 1);
        }
      return;
    }
    int st[12], dy[5], ns = 0, nd = 0;
    for (int i = 0; i < det; ++i) {
      auto [a, b, c, d] = seq[i];
      if (active[i])
        dy[nd++] = val(cl[a], cl[b], cl[c]);
      else
        st[ns++] = dd(cl[a], cl[b], cl[c], cl[d]);
    }
    for (int i = 4 * det; i < 4 * det + 2 * pairs; i += 2) {
      int u = g[i], v = g[i + 1];
      if (u == chosen && v == chosen)
        dy[nd++] = 350;
      else if (u == chosen || v == chosen)
        dy[nd++] = 343 + cl[u == chosen ? v : u];
      else
        st[ns++] = rr(cl[u], cl[v]);
    }
    if (f) {
      int u = g[4 * det + 2 * pairs];
      if (u == chosen)
        dy[nd++] = 351;
      else
        st[ns++] = fr(cl[u]);
    }
    assert(nd <= 5 && ns <= 12);
    for (int i = 0; i < nj; ++i) {
      int p = sgn;
      for (int j = 0; j < ns; ++j)
        p = p * scalars[i][st[j]] % P;
      if (!p)
        continue;
      for (int j = 0; j < cubes; ++j)
        p = p * pts2[i].q[cl[j]] % P;
      for (int t = 0; t < nv; ++t) {
        int h = p;
        for (int j = 0; j < nd; ++j)
          h = h * delta[i][dy[j]][t] % P;
        accum[i][t] += h;
      }
    }
  };
  solve(solve, 0);
}
Solver rank_solver;
void clear_rank() {
  rank_solver.rank = 0;
  for (auto &v : rank_solver.basis)
    v.fill(0);
}
template <int nj, bool quotient> void one(Pattern pat, bool include = true) {
  auto g = graph_word(pat);
  if (!include)
    return;
  for (auto &v : accum)
    fill_n(v, modes, 0);
  if (pat.n == 1)
    compute<nj, 4>(pat, g, markA);
  else
    compute<nj, modes>(pat, g, markA);
  if (pat.sym)
    compute<nj, modes>(pat, g, markB);
  Vec v{};
  for (int j = 0; j < nj; ++j) {
    if (pat.n == 1) {
      for (int k = 0; k < 10; ++k)
        for (int b = 0; b < 4; ++b) {
          auto [i, l] = xp[k];
          v[j * 40 + 10 * b + k] =
              red((b == i) * accum[j][l] + (b == l) * accum[j][i]);
        }
    } else {
      for (int b = 0; b < (quotient ? 26 : 40); ++b) {
        int64_t h = 0;
        for (int t = 0; t < modes; ++t)
          h += accum[j][t] * (quotient ? tracefree[j][t][b] : matrix[j][t][b]);
        v[j * (quotient ? 26 : 40) + b] = red(h);
      }
    }
  }
  rank_solver.add(v);
}
void fifth_radial() {
  auto g = make<9, 2, 5, 2>();
  int64_t sums[4][5]{};
  colours<9, 2, 5, 2>(g, [&](int j, int h, auto r, int, int) {
    if (j)
      return;
    for (int i = 0; i < 4; ++i)
      for (int m = 0; m < 5; ++m) {
        int x = 1, y = 0, t = 0;
        for (int k : r) {
          int u = d(k, i), v = d(k, m);
          t = t * u + y * v;
          y = y * u + x * v;
          x *= u;
        }
        sums[i][m] += t * h;
      }
  });
  Vec v{};
  auto &[q, z, R] = X[0];
  for (int i = 0; i < 4; ++i) {
    int a[4]{};
    for (int k = 0; k < 4; ++k)
      a[k] = red(sums[i][k] * q[k] - sums[i][4] * q[4]);
    for (int k = 0; k < 4; ++k)
      for (int l = k + 1; l < 4; ++l)
        if (k != i && l != i)
          v[10 * i + 2 * k + l] = red(z[l] * a[k] - z[k] * a[l]);
  }
  rank_solver.add(v);
}
// Replace the fourth-power interpolation table by the values on
// l_i+t l_m for t=0,...,5. Only R(A,A) is quadratic in the variable leg.
void change_fifth() {
  const int L[6]{225, -770, 1070, -780, 305, -50};
  for (int m = 0; m <= 5; ++m) {
    int v = 0;
    for (int i = 0; i <= 5; ++i) {
      int w = L[i];
      for (int k = 0; k < m; ++k)
        w *= i;
      v += w;
    }
    assert(v == (m == 2 ? 120 : 0));
  }
  for (int j = 0; j < samples; ++j)
    for (int u = 0; u < dynCount; ++u) {
      int f[5]{};
      for (int i = 0; i < 4; ++i) {
        f[i] = delta[j][u][i];
        f[4] -= f[i];
      }
      auto &R = pts2[j].R;
      for (int i = 0; i < 4; ++i)
        for (int l = 0; l < 5; ++l)
          for (int t = 0; t < 6; ++t)
            delta[j][u][30 * i + 6 * l + t] =
                red(u == 350 ? R[i][i] + 2 * t * R[i][l] + t * t * R[l][l]
                             : f[i] + t * f[l]);
    }
}
template <int nj> void fifth(Pattern pat) {
  auto g = graph_word(pat);
  for (auto &v : accum)
    fill_n(v, 120, 0);
  compute<nj, 120>(pat, g, markA);
  if (pat.sym)
    compute<nj, 120>(pat, g, markB);
  Vec v{};
  for (int j = 0; j < nj; ++j) {
    auto &[q, z, R] = pts2[j];
    int r = 12 * j;
    for (int i = 0; i < 4; ++i) {
      int e[5]{};
      for (int l = 0; l < 5; ++l) {
        const int L[6]{225, -770, 1070, -780, 305, -50};
        int64_t h = 0;
        for (int t = 0; t < 6; ++t)
          h += accum[j][30 * i + 6 * l + t] * L[t];
        e[l] = red(red(h) * q[l]);
      }
      for (int k = 0; k < 4; ++k)
        for (int l = k + 1; l < 4; ++l)
          if (i != k && i != l)
            v[r++] = red((e[k] - e[4]) * z[l] - (e[l] - e[4]) * z[k]);
    }
  }
  rank_solver.add(v);
}
#ifndef RANK_ONE_PAIR_SHARED
int main() {
  cb_setup();
  cout << "prime " << P << endl;
  rng = 9705941739230434535ULL;
  for (int i = 1; i <= 300; ++i)
    one<5, false>({8, 4, 4, 0, 0, 0, 8, true}, i <= 4 || i == 158);
  cout << "rho44 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 5);
  for (int i = 1; i <= 60; ++i)
    one<5, false>({9, 1, 4, 0, 0, 0, 8, false});
  cout << "with_divergence " << rank_solver.rank << endl;
  assert(rank_solver.rank == 7);
  clear_rank();
  rng = 14353845413879437916ULL;
  for (int i = 1; i <= 300; ++i)
    one<8, true>({7, 4, 4, 1, 1, 2, 7, true},
                 i <= 169 || i == 187 || i == 209 || i == 258);
  cout << "derivative44 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 127);
  clear_rank();
  rng = 5130714125031081142ULL;
  for (int i = 1; i <= 750; ++i)
    one<16, true>({7, 4, 5, 2, 0, 2, 7, false},
                  i <= 347 || i == 410 || i == 442 || i == 510 || i == 595 ||
                      i == 656 || i == 732);
  cout << "derivative45 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 293);
  clear_rank();
  for (int i = 1; i <= 60; ++i)
    one<3, true>({9, 4, 0, 1, 1, 0, 7, false});
  cout << "radial44 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 2);
  clear_rank();
  for (int j = 0; j < N; ++j)
    X[j] = pts2[j];
  for (int i = 0; i < 15; ++i)
    fifth_radial();
  cout << "radial45 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 1);
  clear_rank();
  rng = 32881237831ULL;
  for (int i = 0; i < 150; ++i)
    one<4, true>({6, 4, 5, 0, 1, 2, 7, false});
  cout << "derivative45f " << rank_solver.rank << endl;
  assert(rank_solver.rank == 26);
  clear_rank();
  for (int i = 0; i < 180; ++i)
    one<5, true>({6, 4, 6, 1, 0, 2, 7, false});
  cout << "derivative46 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 42);
  clear_rank();
  for (int i = 0; i < 120; ++i)
    one<4, true>({5, 4, 7, 0, 0, 2, 7, false});
  cout << "derivative47 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 1);
  clear_rank();
  change_fifth();
  rng = 58970457ULL;
  for (int i = 0; i < 45; ++i)
    fifth<8>({6, 5, 5, 1, 0, 2, 7, true});
  cout << "derivative55 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 26);
  clear_rank();
  for (int i = 0; i < 60; ++i)
    fifth<4>({5, 5, 6, 0, 0, 2, 7, false});
  cout << "derivative56 " << rank_solver.rank << endl;
  assert(rank_solver.rank == 3);
}
#endif
