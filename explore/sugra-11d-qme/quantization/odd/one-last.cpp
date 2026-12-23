#define RANK_ONE_FIRST_SHARED
#include "one-first.cpp"
// n cubic copies, det full determinants, mark determinant triples,
// npair quadratic pairs, then up to two unpaired cubic legs.
template <int n, int det, int mark, int npair> auto make() {
  static_assert(4 * det + 3 * mark + 2 * npair <= 3 * n);
  array<int, 3 * n> g{};
  while (true) {
    for (int i = 0; i < 3 * n; ++i)
      g[i] = i / 3;
    for (int i = 3 * n - 1; i > 0; --i)
      swap(g[i], g[next_random() % (i + 1)]);
    auto good = [&](int start, int len) {
      for (int i = 0; i < len; ++i)
        for (int j = 0; j < i; ++j)
          if (g[start + i] == g[start + j])
            return false;
      return true;
    };
    bool ok = true;
    for (int j = 0; j < det; ++j)
      ok &= good(4 * j, 4);
    for (int j = 0; j < mark; ++j)
      ok &= good(4 * det + 3 * j, 3);
    for (int j = 0; j < npair; ++j)
      ok &= good(4 * det + 3 * mark + 2 * j, 2);
    if (!ok)
      continue;
    int label[n];
    fill_n(label, n, -1);
    int k = 0;
    for (int &i : g) {
      if (label[i] < 0)
        label[i] = k++;
      i = label[i];
    }
    return g;
  }
}
template <int n, int det, int mark, int npair>
void colours(const array<int, 3 * n> &g, auto fn) {
  int codes = 1;
  for (int i = 4; i < n; ++i)
    codes *= 5;
  for (int code = 0; code < codes; ++code) {
    array<int, n> w{0, 1, 2, 3};
    int c = code;
    for (int j = 4; j < n; ++j) {
      w[j] = c % 5;
      c /= 5;
    }
    int s = 1;
    for (int j = 4; j < 4 * det; j += 4) {
      s *= static_det[w[g[j]]][w[g[j + 1]]][w[g[j + 2]]][w[g[j + 3]]];
      if (!s)
        break;
    }
    if (!s)
      continue;
    for (int i = 4 * det; i < 4 * det + mark * 3; i += 3)
      if (!sign_d[w[g[i]]][w[g[i + 1]]][w[g[i + 2]]]) {
        s = 0;
        break;
      }
    if (!s)
      continue;
    for (auto &p : perm) {
      // A permutation of the five forms multiplies each full
      // determinant by its sign. Marked ones are recomputed.
      int sign = s * (det % 2 ? sinc(p) : 1);
      array<int, mark> r{};
      for (int j = 0; j < mark; ++j) {
        int i = 4 * det + 3 * j, a = p[w[g[i]]], b = p[w[g[i + 1]]],
            c = p[w[g[i + 2]]];
        sign *= sign_d[a][b][c];
        r[j] = pair_d[a][b][c];
      }
      for (int j = 0; j < N; ++j) {
        auto &[q, z, R] = X[j];
        int h = sign;
        for (auto i : w)
          h = h * q[p[i]] % P;
        for (int i = 4 * det + mark * 3; i < 4 * det + mark * 3 + 2 * npair;
             i += 2)
          h = h * R[p[w[g[i]]]][p[w[g[i + 1]]]] % P;
        fn(j, h, r, p[w[g[3 * n - 1]]], p[w[g[3 * n - 2]]]);
      }
    }
  }
}
// First test on the full forty vectors. Do not divide out traces here.
Solver raw;
void detW() {
  auto g = make<10, 4, 4, 1>();
  int64_t sums[N][715]{};
  colours<10, 4, 4, 1>(g, [&](int j, int h, auto r, int, int) {
    sums[j][qi_fast[qidx(r)]] += h;
  });
  Vec v{};
  for (int j = 0; j < N; ++j)
    for (int t = 0; t < 40; ++t) {
      int64_t h = 0;
      for (int i = 0; i < 715; ++i)
        h += sums[j][i] * T[j][i][t];
      v[40 * j + t] = red(h);
    }
  raw.add(v);
}
bool detL() {
  auto g = make<11, 8, 0, 0>();
  int64_t sums[N][5]{};
  colours<11, 8, 0, 0>(
      g, [&](int j, int h, auto, int a, int) { sums[j][a] += h; });
  Vec v{}, div{};
  for (int j = 0; j < N; ++j) {
    int p[4]{}, t[4]{};
    auto &R = X[j].R;
    for (int i = 0; i < 4; ++i)
      p[i] = red(sums[j][i] - sums[j][4]);
    for (int i = 0; i < 4; ++i)
      for (int k = 0; k < 4; ++k)
        t[i] += R[i][k] * p[k];
    for (int b = 0; b < 4; ++b)
      for (int k = 0; k < 10; ++k) {
        auto [u, w] = xp[k];
        v[40 * j + 10 * b + k] = red(R[u][w] * p[b]);
        div[40 * j + 10 * b + k] = red((u == b) * t[w] + (w == b) * t[u]);
      }
  }
  if (raw.add(v)) {
    bool independent = raw.add(div);
    assert(independent);
    return true;
  }
  return false;
}
void first_rank() {
  init();
  tests();
  setup_f1();
  for (int i = 0; i < 120; ++i)
    detW();
  assert(raw.rank == 5);
  cout << "prime " << P << " quartic_rank " << raw.rank;
  for (int i = 0; i < 120; ++i)
    if (detL())
      break;
  assert(raw.rank == 7);
  cout << " joint_with_linear_and_divergence " << raw.rank << endl;
}
// Second test. Here we quotient by both traces separately
// for each of three independent outputs modulo z.
Solver deriv;
constexpr int pts = 4;
void traces() {
  static_assert(3 * pts == N);
  for (int j = 0; j < pts; ++j)
    for (int a = 0; a < 3; ++a)
      for (int u = 0; u < 14; ++u) {
        Vec v{};
        auto &z = X[j].z;
        for (int b = 0; b < 4; ++b)
          for (int k = 0; k < 10; ++k) {
            auto [i, l] = xp[k];
            v[(3 * j + a) * 40 + 10 * b + k] =
                u < 10 ? (u == k) * z[b]
                       : (i == b && l == u - 10) + (l == b && i == u - 10);
          }
        assert(deriv.add(v));
      }
}
// Coordinate a of l_i modulo z, multiplied by z_3.
int coord(int j, int i, int a) {
  auto &z = X[j].z;
  return z[3] * ((i == a) - (i == 4)) - z[a] * ((i == 3) - (i == 4));
}
void h4f() {
  auto g = make<9, 1, 6, 2>();
  int64_t sums[pts][715][5]{};
  colours<9, 1, 6, 2>(g, [&](int j, int h, auto r, int a, int) {
    if (j >= pts)
      return;
    for (int i = 4; i < 6; ++i)
      h = h * (X[j].z[pairs[r[i]][0]] - X[j].z[pairs[r[i]][1]]) % P;
    sums[j][qi_fast[qidx({r[0], r[1], r[2], r[3]})]][a] += h;
  });
  Vec v{};
  for (int j = 0; j < pts; ++j) {
    int s[715][3]{};
    for (int i = 0; i < 715; ++i)
      for (int a = 0; a < 3; ++a)
        for (int k = 0; k < 5; ++k)
          s[i][a] = red(s[i][a] + sums[j][i][k] * coord(j, k, a));
    for (int t = 0; t < 40; ++t)
      for (int a = 0; a < 3; ++a) {
        int64_t h = 0;
        for (int i = 0; i < 715; ++i)
          h += s[i][a] * T[j][i][t];
        v[(3 * j + a) * 40 + t] = red(h);
      }
  }
  deriv.add(v);
}
// The two terms in the derivative of a symmetric quadratic.
void h2f() {
  auto g = make<10, 5, 2, 1>();
  int64_t sums[pts][5][5]{};
  colours<10, 5, 2, 1>(g, [&](int j, int h, auto r, int a, int b) {
    if (j >= pts)
      return;
    for (int i = 0; i < 2; ++i)
      h = h * (X[j].z[pairs[r[i]][0]] - X[j].z[pairs[r[i]][1]]) % P;
    sums[j][a][b] += h;
    sums[j][b][a] += h;
  });
  Vec v{};
  for (int j = 0; j < pts; ++j)
    for (int b = 0; b < 4; ++b)
      for (int a = 0; a < 3; ++a) {
        int64_t h = 0;
        for (int i = 0; i < 5; ++i)
          h += (sums[j][b][i] - sums[j][4][i]) * coord(j, i, a);
        for (int k = 0; k < 10; ++k) {
          auto [u, w] = xp[k];
          v[(3 * j + a) * 40 + 10 * b + k] = red(red(h) * X[j].R[u][w]);
        }
      }
  deriv.add(v);
}
#ifndef RANK_ONE_LAST_SHARED
int main() {
  first_rank();
  traces();
  int start = deriv.rank;
  assert(start == 168);
  cout << "trace_rank " << start << endl;
  for (int i = 1; i <= 180; ++i) {
    h4f();
    if (i % 60 == 0)
      cout << "quartic_derivative_graphs " << i << " gain "
           << deriv.rank - start << endl;
  }
  assert(deriv.rank - start == 98);
  for (int i = 1; i <= 30; ++i)
    h2f();
  assert(deriv.rank - start == 101);
  cout << "quadratic_derivative_graphs 30 joint_gain " << deriv.rank - start
       << endl;
}
#endif
