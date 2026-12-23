#define RANK_ONE_FIRST_SHARED
#include "one-first.cpp"
// Five ordinary determinants, two determinants marked by z, five R pairs.
using Zg = array<int, 36>;
Zg next_zg() {
  Zg g{};
  while (true) {
    for (int i = 0; i < 36; ++i)
      g[i] = i / 3;
    for (int i = 35; i > 0; --i)
      swap(g[i], g[next_random() % (i + 1)]);
    auto good = [&](int start, int n) {
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j)
          if (g[start + i] == g[start + j])
            return false;
      return true;
    };
    bool ok = true;
    for (int j = 0; j < 5; ++j)
      ok &= good(4 * j, 4);
    for (int j = 0; j < 2; ++j)
      ok &= good(20 + 3 * j, 3);
    for (int j = 0; j < 5; ++j)
      ok &= good(26 + 2 * j, 2);
    if (!ok)
      continue;
    int label[12];
    fill_n(label, 12, -1);
    int k = 0;
    for (int &i : g) {
      if (label[i] < 0)
        label[i] = k++;
      i = label[i];
    }
    return g;
  }
}
// Each of the 15 redundant pairings is linear in the ten independent ones.
int pairnum[5][5], cube[4][4][4], D[15][10];
int mat[N][20][20];
vector<Pair> allpair;
int li(int i, int b) { return (i == b) - (i == 4); }
void setup_zero() {
  for (int i = 0; i < 5; ++i)
    for (int j = i; j < 5; ++j) {
      int v = allpair.size();
      allpair.push_back({i, j});
      pairnum[i][j] = pairnum[j][i] = v;
      for (int k = 0; k < 10; ++k) {
        auto [a, b] = xp[k];
        D[v][k] = li(i, a) * li(j, b) + (a != b) * li(i, b) * li(j, a);
      }
    }
  int c = 0;
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j)
      for (int k = j; k < 4; ++k) {
        array<int, 3> w{i, j, k};
        do {
          cube[w[0]][w[1]][w[2]] = c;
        } while (next_permutation(w.begin(), w.end()));
        ++c;
      }
  assert(c == 20);
  // Invert the tangent frame l_i^3 and l_a partial_b Q in the cubic monomials.
  for (int t = 0; t < N; ++t) {
    auto &m = mat[t];
    for (int i = 0; i < 4; ++i)
      m[i][cube[i][i][i]] = 1;
    for (int a = 0; a < 4; ++a)
      for (int b = 0; b < 4; ++b)
        for (int i = 0; i < 4; ++i)
          for (int j = 0; j < 4; ++j)
            for (int l = 0; l < 5; ++l)
              m[4 + 4 * a + b][cube[a][i][j]] +=
                  3 * X[t].q[l] * li(l, b) * li(l, i) * li(l, j);
    int a[20][40]{};
    for (int i = 0; i < 20; ++i) {
      a[i][20 + i] = 1;
      for (int j = 0; j < 20; ++j)
        a[i][j] = red(m[i][j]);
    }
    for (int j = 0; j < 20; ++j) {
      int h = j;
      while (h < 20 && !a[h][j])
        h++;
      assert(h < 20);
      swap(a[j], a[h]);
      int sc = inv[a[j][j]];
      for (int u = 0; u < 40; ++u)
        a[j][u] = a[j][u] * sc % P;
      for (int i = 0; i < 20; ++i)
        if (i != j) {
          int q = a[i][j];
          for (int v = 0; v < 40; ++v)
            a[i][v] = red(a[i][v] - q * a[j][v]);
        }
    }
    for (int i = 0; i < 20; ++i)
      for (int j = 0; j < 20; ++j)
        m[i][j] = a[i][20 + j];
  }
}
constexpr int V = 40;
Point values[V];
Solver valueSolver;
struct Der {
  int64_t scalar = 0;
  int64_t H[15]{}, z[15][4]{}, q[15][4]{}, r[15][15]{};
};
// All partial derivatives are ambient, before the incidence equations.
Vec polynomial(const Zg &g, Der (&A)[N]) {
  int64_t checks[V]{};
  for (int code = 0; code < 390625; ++code) {
    array<int, 12> w{0, 1, 2, 3};
    int c = code;
    for (int j = 4; j < 12; ++j) {
      w[j] = c % 5;
      c /= 5;
    }
    int s = 1;
    for (int j = 4; j < 20; j += 4) {
      s *= static_det[w[g[j]]][w[g[j + 1]]][w[g[j + 2]]][w[g[j + 3]]];
      if (!s)
        break;
    }
    if (!s)
      continue;
    if (!sign_d[w[g[20]]][w[g[21]]][w[g[22]]] ||
        !sign_d[w[g[23]]][w[g[24]]][w[g[25]]])
      continue;
    for (auto &p : perm) {
      int sign = s * sinc(p);
      int r[2];
      int ai[5], bi[5], e[5];
      for (int j = 0; j < 2; ++j) {
        int i = 20 + 3 * j, a = p[w[g[i]]], b = p[w[g[i + 1]]],
            c = p[w[g[i + 2]]];
        sign *= sign_d[a][b][c];
        r[j] = pair_d[a][b][c];
      }
      for (int j = 0; j < 5; ++j) {
        ai[j] = p[w[g[26 + 2 * j]]];
        bi[j] = p[w[g[27 + 2 * j]]];
        e[j] = pairnum[ai[j]][bi[j]];
      }
      Five counts{};
      for (auto j : w)
        counts[p[j]]++;
      for (int j = -V; j < N; ++j) {
        auto &[q, z, R] = j < 0 ? values[j + V] : X[j];
        int h = sign;
        for (auto i : w)
          h = h * q[p[i]] % P;
        int z0 = z[pairs[r[0]][0]] - z[pairs[r[0]][1]],
            z1 = z[pairs[r[1]][0]] - z[pairs[r[1]][1]];
        int Rv[5];
        for (int i = 0; i < 5; ++i)
          Rv[i] = R[ai[i]][bi[i]];
        int whole = h * z0 % P * z1 % P;
        for (int a : Rv)
          whole = whole * a % P;
        if (j < 0) {
          checks[j + V] += whole;
          continue;
        }
        auto &m = A[j];
        m.scalar += whole;
        for (int i = 0; i < 5; ++i) {
          int v = e[i];
          int x = h;
          for (int k = 0; k < 5; ++k)
            if (k != i)
              x = x * Rv[k] % P;
          int y = x * z0 % P * z1 % P;
          m.H[v] += y;
          for (int b = 0; b < 4; ++b) {
            m.q[v][b] += y * counts[b] * inv[q[b]] % P;
            m.z[v][b] += x * (z1 * d(r[0], b) + z0 * d(r[1], b)) % P;
          }
          for (int l = 0; l < i; ++l) {
            int u = h * z0 % P * z1 % P;
            for (int k = 0; k < 5; ++k)
              if (k != i && k != l)
                u = u * Rv[k] % P;
            m.r[v][e[l]] += u;
            m.r[e[l]][v] += u;
          }
        }
      }
    }
  }
  Vec v{};
  for (int i = 0; i < V; ++i)
    v[i] = red(checks[i]);
  return v;
}
Vec mixed(const Der (&A)[N]) {
  Vec out{};
  for (int t = 0; t < N; ++t) {
    auto &[q, z, R] = X[t];
    auto &m = A[t];
    int64_t euler = 0;
    for (int v = 0; v < 15; ++v) {
      auto [i, j] = allpair[v];
      euler += m.H[v] * R[i][j];
      int64_t testR = 0, testZ = 0;
      for (int k = 0; k < 4; ++k)
        testZ += z[k] * m.z[v][k];
      for (int k = 0; k < 15; ++k) {
        auto [a, b] = allpair[k];
        testR += R[a][b] * m.r[v][k];
      }
      assert(red(testZ - 2 * m.H[v]) == 0 && red(testR - 4 * m.H[v]) == 0);
    }
    assert(red(euler - 5 * m.scalar) == 0);
    int H[20][10]{};
    for (int k = 0; k < 10; ++k) {
      int64_t l[20]{};
      // Differentiate first in R, then in the four q_i and 16 GL directions.
      int64_t base = 0;
      for (int v = 0; v < 15; ++v)
        if (D[v][k]) {
          base += D[v][k] * m.H[v];
          for (int i = 0; i < 4; ++i)
            l[i] += D[v][k] * m.q[v][i];
          for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b) {
              int h = 4 + 4 * a + b;
              int64_t u = 7 * (a == b) * m.H[v] - z[b] * m.z[v][a];
              for (int i = 0; i < 15; ++i) {
                auto [c, dv] = allpair[i];
                u += int64_t(li(c, b) * R[a][dv] + li(dv, b) * R[c][a]) *
                     m.r[v][i];
              }
              l[h] += D[v][k] * u;
            }
        }
      // Terms where the R derivative hits the GL vector field on R.
      auto [i, j] = xp[k];
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) {
          int h = 4 + 4 * a + b;
          for (int u = 0; u < 15; ++u) {
            auto [c, e] = allpair[u];
            int h1 = (i == a) * li(e, j) + (j == a && i != j) * li(e, i);
            int h2 = (i == a) * li(c, j) + (j == a && i != j) * li(c, i);
            l[h] += (li(c, b) * h1 + li(e, b) * h2) * m.H[u];
          }
        }
      assert(red(l[4] + l[9] + l[14] + l[19] - 36 * base) == 0);
      for (int r = 0; r < 20; ++r) {
        int64_t h = 0;
        for (int c = 0; c < 20; ++c)
          h += int64_t(mat[t][r][c]) * red(l[c]);
        H[r][k] = red(h);
      }
    }
    for (int b = 0; b < 4; ++b)
      for (int i = 0; i < 10; ++i) {
        auto [j, k] = xp[i];
        int a = 0;
        for (int c = 0; c < 10; ++c) {
          auto [u, v] = xp[c];
          a += (b == u) * H[cube[j][k][v]][c] + (b == v) * H[cube[j][k][u]][c];
        }
        out[t * 40 + 10 * b + i] = red(a);
      }
  }
  return out;
}
int main() {
  init();
  tests();
  setup_f1();
  setup_zero();
  int start = solver.rank;
  for (int i = 1; i <= 220; ++i) {
    auto g = graph();
    step(g);
  }
  assert(solver.rank - start == 185);
  for (int i = 1; i <= 120; ++i)
    eval_f1(next_f1());
  assert(solver.rank - start == 203);
  cout << "prime " << P << " initial_gain " << solver.rank - start << endl;
  array<Zg, 45> graphs{};
  for (auto &g : graphs)
    g = next_zg();
  for (auto &p : values)
    gen_point(p);
  for (int i = 1; i <= 45; ++i) {
    Der A[N]{};
    auto v = polynomial(graphs[i - 1], A);
    if (valueSolver.add(v)) {
      bool add = solver.add(mixed(A));
      assert(add);
    }
    assert(valueSolver.rank <= 21);
    if (i % 15 == 0)
      cout << "leading_graphs " << i << " value_rank " << valueSolver.rank
           << " joint_gain " << solver.rank - start << endl;
  }
  assert(valueSolver.rank == 21 && solver.rank - start == 224);
}
