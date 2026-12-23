#define RANK_ONE_LAST_SHARED
#include "one-last.cpp"
// n = degree of the potential, a = number of cubics,
// b = pairs, f = linear outputs.
int Dz[N][5][5][5];
void init_single() {
  init();
  tests();
  setup_f1();
  for (int j = 0; j < N; ++j)
    for (int a = 0; a < 5; ++a)
      for (int b = 0; b < 5; ++b)
        for (int c = 0; c < 5; ++c) {
          auto [u, v] = pairs[pair_d[a][b][c]];
          Dz[j][a][b][c] = sign_d[a][b][c] * (X[j].z[u] - X[j].z[v]);
        }
}
Solver check;
// "shared" counts determinants with both a z and an input leg.
// The last shared pairs are completed by the two external legs.
// The last f slots are projected to linear outputs modulo z.
template <int n, int a, int b, int f, int shared> void eval_single() {
  constexpr int det = 5 - n + shared, marks = n - shared,
                cut = 4 * det + 3 * (marks + 2 - shared);
  static_assert(cut + 2 * shared + 2 * b + f == 3 * a);
  auto g = make<a, det, marks + 2 - shared, b + shared>();
  int64_t values[N][4][5]{};
  int codes = 1;
  for (int i = (det ? 4 : 3); i < a; ++i)
    codes *= 5;
  for (int code = 0; code < codes; ++code) {
    array<int, a> w{0, 1, 2, 3};
    int h = code;
    for (int i = (det ? 4 : 3); i < a; ++i) {
      w[i] = h % 5;
      h /= 5;
    }
    int sign = 1;
    for (int i = 0; i < 4 * det; i += 4)
      sign *= static_det[w[g[i]]][w[g[i + 1]]][w[g[i + 2]]][w[g[i + 3]]];
    if (!sign)
      continue;
    for (int i = 4 * det; i < cut; i += 3)
      if (!sign_d[w[g[i]]][w[g[i + 1]]][w[g[i + 2]]]) {
        sign = 0;
        break;
      }
    if (!sign)
      continue;
    for (int i = cut; i < cut + 2 * shared; i += 2)
      if (w[g[i]] == w[g[i + 1]])
        sign = 0;
    if (!sign)
      continue;
    for (auto &p : perm) {
      if (!det && p[3] > p[4])
        continue;
      int s = sign * (det % 2 ? sinc(p) : 1), r[marks + 2 - shared];
      for (int i = 4 * det; i < cut; i += 3) {
        int u = p[w[g[i]]], v = p[w[g[i + 1]]], t = p[w[g[i + 2]]];
        s *= sign_d[u][v][t];
        r[(i - 4 * det) / 3] = pair_d[u][v][t];
      }
      int A = 0, B = 1, C = 0, D = 1;
      if constexpr (shared >= 1) {
        A = p[w[g[cut]]];
        B = p[w[g[cut + 1]]];
      }
      if constexpr (shared >= 2) {
        C = p[w[g[cut + 2]]];
        D = p[w[g[cut + 3]]];
      }
      // Coefficients of degrees 0,1,2 after putting l_i + t l_m in
      // all input legs in the singly marked determinants.
      int coeff[4][5][3]{};
      for (int i = 0; i < 4; ++i)
        for (int l = 0; l < 5; ++l) {
          auto &d0 = coeff[i][l];
          d0[0] = 1;
          for (int q = 0; q < marks; ++q) {
            int u = r[q];
            int x = d(u, i), y = d(u, l);
            d0[2] = d0[2] * x + d0[1] * y;
            d0[1] = d0[1] * x + d0[0] * y;
            d0[0] *= x;
          }
        }
      for (int j = 0; j < N; ++j) {
        auto &[q, z, R] = X[j];
        int u = s;
        for (int t : w)
          u = u * q[p[t]] % P;
        for (int i = cut + 2 * shared; i < cut + 2 * shared + 2 * b; i += 2)
          u = u * R[p[w[g[i]]]][p[w[g[i + 1]]]] % P;
        for (int i = 3 * a - f; i < 3 * a; ++i)
          u = u * coord(j, p[w[g[i]]], 0) % P;
        for (int k = marks; k < marks + 2 - shared; ++k)
          u = u * (z[pairs[r[k]][0]] - z[pairs[r[k]][1]]) % P;
        if (!u)
          continue;
        auto &m = Dz[j][A][B];
        auto &k = Dz[j][C][D];
        for (int i = 0; i < 4; ++i)
          for (int l = 0; l < 5; ++l) {
            // Complete the product with the doubly marked determinants.
            auto [x, y, t] = coeff[i][l];
            int v = x * m[l] * k[l] + y * (m[l] * k[i] + m[i] * k[l]) +
                    t * m[i] * k[i];
            if constexpr (shared == 0)
              v = t;
            if constexpr (shared == 1)
              v = y * m[l] + t * m[i];
            values[j][i][l] += int64_t(v) * u % P;
          }
      }
    }
  }
  // Traceless field l_i^(n-2) (z_l partial_k - z_k partial_l).
  Vec v{};
  for (int j = 0; j < N; ++j)
    for (int i = 0; i < 4; ++i) {
      int eval[4]{};
      for (int k = 0; k < 4; ++k)
        eval[k] =
            red(values[j][i][k] * X[j].q[k] - values[j][i][4] * X[j].q[4]);
      for (int k = 0; k < 4; ++k)
        for (int l = k + 1; l < 4; ++l)
          if (k != i && l != i)
            v[j * 40 + i * 10 + 2 * k + l] =
                red(eval[k] * X[j].z[l] - eval[l] * X[j].z[k]);
    }
  check.add(v);
}
template <int n, int a, int b, int f> void run(int count, int expected) {
  for (auto &v : check.basis)
    v.fill(0);
  check.rank = 0;
  for (int i = 0; i < count; ++i)
    eval_single<n, a, b, f, 2>();
  if constexpr (n <= 6)
    for (int i = 0; i < count; ++i)
      eval_single<n, a, b, f, 1>();
  if constexpr (n <= 5)
    for (int i = 0; i < count; ++i)
      eval_single<n, a, b, f, 0>();
  assert(check.rank == expected);
  cout << "n " << n << " f " << f << " rank " << check.rank << endl;
}

void quartet() {
  auto g = make<8, 1, 6, 0>();
  int64_t coeff[N][715]{};
  colours<8, 1, 6, 0>(g, [&](int j, int h, auto r, int a, int b) {
    auto &z = X[j].z;
    for (int i = 4; i < 6; ++i)
      h = h * (z[pairs[r[i]][0]] - z[pairs[r[i]][1]]) % P;
    coeff[j][qi_fast[qidx({r[0], r[1], r[2], r[3]})]] +=
        h * coord(j, a, 0) % P * coord(j, b, 0) % P;
  });
  Vec v{};
  for (int j = 0; j < N; ++j)
    for (int b = 0; b < 40; ++b) {
      int64_t x = 0;
      for (int k = 0; k < 715; ++k)
        x += coeff[j][k] * T[j][k][b];
      v[40 * j + b] = red(x);
    }
  solver.add(v);
}
// Degree-eight determinant maps before imposing traces on cubic fields.
Solver invariant;
void fifthC() {
  auto g = make<9, 3, 5, 0>();
  int64_t sums[4][5]{};
  colours<9, 3, 5, 0>(g, [&](int j, int h, auto r, int, int) {
    if (j)
      return;
    for (int i = 0; i < 4; ++i)
      for (int m = 0; m < 5; ++m) {
        int x = 1, y = 0, t = 0;
        for (int k : r) {
          int p = d(k, i), q = d(k, m);
          t = t * p + y * q;
          y = y * p + x * q;
          x *= p;
        }
        sums[i][m] += t * h;
      }
  });
  Vec v{};
  for (int i = 0; i < 4; ++i)
    for (int k = 0; k < 4; ++k)
      v[i * 4 + k] = red(sums[i][k] * X[0].q[k] - sums[i][4] * X[0].q[4]);
  invariant.add(v);
}
void divergence() {
  auto g = make<10, 6, 2, 0>();
  Vec v{};
  colours<10, 6, 2, 0>(g, [&](int j, int h, auto r, int, int) {
    if (j)
      return;
    for (int i = 0; i < 4; ++i)
      v[5 * i] = red(v[5 * i] + h * d(r[0], i) * d(r[1], i));
  });
  invariant.add(v);
}
int main() {
  init_single();
  for (int i = 0; i < 200; ++i)
    quartet();
  assert(solver.rank - 168 == 6);
  cout << "prime " << P << " quartic_gain " << solver.rank - 168 << endl;
  run<5, 8, 1, 1>(65, 22);
  run<6, 8, 2, 0>(120, 20);
  run<6, 7, 0, 1>(20, 1);
  run<7, 7, 1, 0>(20, 1);
  for (int i = 0; i < 30; ++i)
    fifthC();
  assert(invariant.rank == 1);
  cout << "fifth_determinant " << invariant.rank << endl;
  for (int i = 0; i < 30; ++i)
    divergence();
  assert(invariant.rank == 2);
  cout << "with_divergence " << invariant.rank << endl;
}
