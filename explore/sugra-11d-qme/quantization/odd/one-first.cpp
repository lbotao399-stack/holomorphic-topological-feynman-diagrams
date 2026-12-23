// The joint positive-vector test in one-first.md.
#define RANK_ONE_SHARED
#include "one-penta.cpp"
// Five determinants of four cubic legs, then two marked determinants.
// The next six legs form three quadratic pairs. One linear leg remains.
using Fgraph = array<int, 33>;
Fgraph next_f1() {
  Fgraph g{};
  while (true) {
    for (int i = 0; i < 33; ++i)
      g[i] = i / 3;
    for (int i = 32; i > 0; --i)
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
    for (int j = 0; j < 3; ++j)
      ok &= good(26 + 2 * j, 2);
    if (!ok)
      continue;
    int label[11];
    fill_n(label, 11, -1);
    int k = 0;
    for (int &i : g) {
      if (label[i] < 0)
        label[i] = k++;
      i = label[i];
    }
    return g;
  }
}
int static_det[5][5][5][5]{};
void setup_f1() {
  for (auto &p : perm)
    static_det[p[0]][p[1]][p[2]][p[3]] = sinc(p);
}
bool eval_f1(Fgraph g) {
  int64_t coeff[N][5]{};
  for (int code = 0; code < 78125; ++code) {
    array<int, 11> w{0, 1, 2, 3};
    int c = code;
    for (int j = 4; j < 11; ++j) {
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
      for (int j = 0; j < 2; ++j) {
        int i = 20 + 3 * j, a = p[w[g[i]]], b = p[w[g[i + 1]]],
            c = p[w[g[i + 2]]];
        sign *= sign_d[a][b][c];
        r[j] = pair_d[a][b][c];
      }
      int b = p[w[g[32]]];
      for (int j = 0; j < N; ++j) {
        auto &[q, z, R] = X[j];
        int64_t h = sign;
        for (int i = 0; i < 11; ++i)
          h = h * q[p[w[i]]] % P;
        for (int i = 26; i < 32; i += 2)
          h = h * R[p[w[g[i]]]][p[w[g[i + 1]]]] % P;
        for (int i = 0; i < 2; ++i)
          h = h * (z[pairs[r[i]][0]] - z[pairs[r[i]][1]]) % P;
        coeff[j][b] += h;
      }
    }
  }
  Vec v{};
  for (int j = 0; j < N; ++j)
    for (int b = 0; b < 4; ++b)
      for (int l = 0; l < 10; ++l) {
        auto [i, k] = xp[l];
        v[40 * j + 10 * b + l] =
            red((coeff[j][b] - coeff[j][4]) * X[j].R[i][k]);
      }
  return solver.add(v);
}
#ifndef RANK_ONE_FIRST_SHARED
int main() {
  init();
  tests();
  setup_f1();
  int start = solver.rank;
  for (int i = 1; i <= 220; ++i) {
    auto g = graph();
    step(g);
  }
  assert(solver.rank - start == 185);
  cout << "prime " << P << " initial_gain " << solver.rank - start << endl;
  for (int i = 1; i <= 120; ++i) {
    auto g = next_f1();
    eval_f1(g);
    assert(solver.rank - start <= 203);
    if (i % 30 == 0)
      cout << "first_graphs " << i << " joint_gain " << solver.rank - start
           << endl;
  }
  assert(solver.rank - start == 203);
}
#endif
