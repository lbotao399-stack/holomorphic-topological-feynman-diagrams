#define RANK_ONE_LAST_SHARED
#include "one-last.cpp"
constexpr int M5 = 4;
vector<array<int, 3>> cubics;
int id_pair[4][4];
int T5[M5][2002][80];
int id5[100000];
int idx5(Five r) {
  return r[0] + 10 * r[1] + 100 * r[2] + 1000 * r[3] + 10000 * r[4];
}
// Polarization of five differences on l_i l_j l_k l_m^2.
// The resulting coefficient is 20 times evaluation on ZQ.
void test5() {
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j)
      for (int k = j; k < 4; ++k)
        cubics.push_back({i, j, k});
  for (int i = 0; i < 10; ++i) {
    auto [u, v] = xp[i];
    id_pair[u][v] = id_pair[v][u] = i;
  }
  int nr = 0;
  for (int a = 0; a < 10; ++a)
    for (int b = a; b < 10; ++b)
      for (int c = b; c < 10; ++c)
        for (int e = c; e < 10; ++e)
          for (int f = e; f < 10; ++f) {
            Five r{a, b, c, e, f};
            do {
              id5[idx5(r)] = nr;
            } while (next_permutation(r.begin(), r.end()));
            for (int i = 0; i < 20; ++i)
              for (int m = 0; m < 5; ++m) {
                auto [u, v, w] = cubics[i];
                int coeff = 0;
                for (auto p : perm)
                  if (p[3] < p[4])
                    coeff += d(r[p[0]], u) * d(r[p[1]], v) * d(r[p[2]], w) *
                             d(r[p[3]], m) * d(r[p[4]], m);
                for (int j = 0; j < M5; ++j)
                  for (int b = 0; b < 4; ++b)
                    T5[j][nr][20 * b + i] +=
                        coeff * X[j].q[m] * ((m == b) - (m == 4));
              }
            for (int j = 0; j < M5; ++j)
              for (int i = 0; i < 80; ++i)
                T5[j][nr][i] = red(T5[j][nr][i]);
            ++nr;
          }
  assert(nr == 2002);
  for (int j = 0; j < M5; ++j)
    for (int h = 0; h < 30; ++h) {
      Vec v{};
      for (int i = 0; i < 20; ++i)
        for (int b = 0; b < 4; ++b) {
          auto [k, l, u] = cubics[i];
          v[80 * j + 20 * b + i] =
              h < 20 ? (i == h) * X[j].z[b]
                     : (b == k && id_pair[l][u] == h - 20) +
                           (b == l && id_pair[k][u] == h - 20) +
                           (b == u && id_pair[k][l] == h - 20);
        }
      assert(raw.add(v));
    }
}
// Each graph has seven marked triples and three R pairs.
// Fix colours 0,1,2 of the first triple and order the unused two
// colours in the permutation to count each assignment exactly once.
void next5() {
  auto g = make<9, 0, 7, 3>();
  int64_t sums[M5][2002]{};
  for (int h = 0; h < 15625; ++h) {
    int u = h;
    array<int, 9> w{0, 1, 2};
    for (int i = 3; i < 9; ++i) {
      w[i] = u % 5;
      u /= 5;
    }
    bool good = true;
    for (int i = 3; i < 21; i += 3)
      if (!sign_d[w[g[i]]][w[g[i + 1]]][w[g[i + 2]]]) {
        good = false;
        break;
      }
    if (!good)
      continue;
    for (auto p : perm)
      if (p[3] < p[4]) {
        int sign = 1;
        int r[7];
        for (int i = 0; i < 7; ++i) {
          int a = p[w[g[3 * i]]], b = p[w[g[3 * i + 1]]],
              c = p[w[g[3 * i + 2]]];
          sign *= sign_d[a][b][c];
          r[i] = pair_d[a][b][c];
        }
        int t = id5[idx5({r[0], r[1], r[2], r[3], r[4]})];
        for (int j = 0; j < M5; ++j) {
          auto &[q, z, R] = X[j];
          int v = sign;
          for (auto i : w)
            v = v * q[p[i]] % P;
          for (int i = 21; i < 27; i += 2)
            v = v * R[p[w[g[i]]]][p[w[g[i + 1]]]] % P;
          for (int i = 5; i < 7; ++i)
            v = v * (z[pairs[r[i]][0]] - z[pairs[r[i]][1]]) % P;
          sums[j][t] += v;
        }
      }
  }
  Vec v{};
  for (int j = 0; j < M5; ++j)
    for (int b = 0; b < 80; ++b) {
      int64_t h = 0;
      for (int t = 0; t < 2002; ++t)
        h += sums[j][t] * T5[j][t][b];
      v[80 * j + b] = red(h);
    }
  raw.add(v);
}
// The seventh determinant has marked last leg z, coded 5.
// Two additional cubic copies are replaced by z^3.
int64_t rad5(const Fgraph &g) {
  int64_t result = 0;
  vector<int> fin[11], prev[11];
  for (int i = 0; i < 33;) {
    int n = i < 24 ? 4 : i < 27 ? 3 : 2;
    int mx = 0;
    for (int j = 0; j < n; ++j) {
      mx = max(mx, g[i + j]);
      if (n > 2)
        for (int k = 0; k < n; ++k)
          if (g[i + j] > g[i + k])
            prev[g[i + j]].push_back(g[i + k]);
    }
    fin[mx].push_back(i);
    i += n;
  }
  auto solve = [&](auto &self, int j, int v, int n) -> void {
    if (!v || n > 2 || n + 11 - j < 2)
      return;
    if (j == 11) {
      result += v;
      return;
    }
    for (int x = 0; x <= 5; ++x) {
      if (x == 5 && n == 2)
        continue;
      bool ok = true;
      for (int a : prev[j])
        if (color[a] == x) {
          ok = false;
          break;
        }
      if (!ok)
        continue;
      color[j] = x;
      int z = v * (x == 5 ? 1 : X[0].q[x]) % P;
      for (int i : fin[j]) {
        int a = color[g[i]], b = color[g[i + 1]];
        z = z *
            (i < 27 ? D4[a][b][color[g[i + 2]]][i == 24 ? 5 : color[g[i + 3]]]
                    : RR[a][b]) %
            P;
      }
      self(self, j + 1, z, n + (x == 5));
    }
  };
  solve(solve, 0, 1, 0);
  return red(2 * result);
}
int main() {
  init();
  tests();
  setup_f1();
  test5();
  int start = raw.rank;
  assert(start == 30 * M5);
  cout << "prime " << P << " trace_rank " << start << endl;
  for (int i = 1; i <= 150; ++i) {
    next5();
    if (i % 30 == 0)
      cout << "fifth_graphs " << i << " gain " << raw.rank - start << endl;
  }
  assert(raw.rank - start == 78);
  // Reuse the direct four-dimensional determinants on the five
  // coordinate forms and z, and the full R pairings.
  int check = radial();
  assert(check == (P == 1009 ? 643 : 633));
  const Fgraph g{0, 1, 2, 3, 4, 5,  3, 6, 7,  8, 9, 3, 5,  0, 2, 1, 9,
                 7, 5, 6, 8, 6, 10, 4, 2, 10, 9, 8, 7, 10, 1, 0, 4};
  for (int i = 0; i < 11; ++i)
    assert(count(g.begin(), g.end(), i) == 3);
  int h = rad5(g);
  assert(h);
  cout << "radial_second " << h << endl;
}
