#define RANK_ONE_PAIR_SHARED
#include "one-pair.cpp"
// Colours 0..4 are the five pentahedral forms, 5..8 the fixed
// ordinary test forms, and 9 the distinguished z. The varying quartic
// input uses the same 35 interpolation points as in one-pair.cpp.
int fixedM[samples][10110], dynM[samples][1012][modes];
int i3(int a, int b, int c) { return 100 * a + 10 * b + c; }
int i4(int a, int b, int c, int d) { return 1000 * a + 100 * b + 10 * c + d; }
int mpi(int a, int b) { return 10000 + 10 * a + b; }
int mfr(int a) { return 10100 + a; }
void setup_many() {
  cb_setup();
  for (int j = 0; j < samples; ++j) {
    Quad w[10]{};
    auto &[q, z, R] = pts2[j];
    for (int i = 0; i < 4; ++i)
      w[i][i] = 1, w[4][i] = P - 1, w[9][i] = z[i];
    for (int i = 5; i < 9; ++i)
      for (int &h : w[i])
        h = pick();
    auto &sc = fixedM[j];
    auto &dl = dynM[j];
    auto func = [&](Quad x) { return red(z[3] * x[0] - z[0] * x[3]); };
    auto dot = [&](Quad x, Quad y) {
      int64_t h = 0;
      for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 4; ++k)
          h += int64_t(x[i]) * y[k] * R[i][k];
      return red(h);
    };
    for (int i = 0; i < 10; ++i) {
      sc[mfr(i)] = func(w[i]);
      for (int k = 0; k < 10; ++k)
        sc[mpi(i, k)] = dot(w[i], w[k]);
      for (int t = 0; t < modes; ++t)
        dl[1000 + i][t] = dot(tests2[t], w[i]);
    }
    for (int t = 0; t < modes; ++t)
      dl[1010][t] = dot(tests2[t], tests2[t]), dl[1011][t] = func(tests2[t]);
    for (int i = 0; i < 10; ++i)
      for (int k = 0; k < 10; ++k)
        for (int l = 0; l < 10; ++l) {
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
            dl[i3(i, k, l)][t] = det(tests2[t]);
          for (int t = 0; t < 10; ++t)
            sc[i4(i, k, l, t)] = det(w[t]);
        }
  }
}
// cubes counts copies of Q, b counts R pairs, f counts free
// linear outputs, z counts marked z legs. test lists ordinary degrees.
struct Multi {
  int cubes, b, f, z;
  vector<int> test;
};
// Draw the pairs and free leg first, then assign the 28 remaining
// labels to seven determinants without repetitions.
Word sample_graph(const Multi &p) {
  int n = p.test.size();
  int len = 28 + 2 * p.b + p.f;
  Word g{};
  while (true) {
    int count = 0;
    for (int i = 0; i < p.cubes; ++i)
      for (int j = 0; j < 3; ++j)
        g[count++] = i;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < p.test[i]; ++j)
        g[count++] = 10 + i;
    for (int i = 0; i < p.z; ++i)
      g[count++] = 15;
    assert(count == len);
    for (int j = count - 1; j >= 28; --j)
      swap(g[j], g[next_random() % (j + 1)]);
    bool ok = true;
    if (p.f && g[len - 1] == 15)
      ok = false;
    for (int j = 28; j < 28 + 2 * p.b; j += 2)
      if (g[j] == g[j + 1] && (g[j] < 10 || g[j] == 15))
        ok = false;
    if (!ok)
      continue;
    int used[7]{};
    for (int j = 0; j < 28; ++j) {
      int choices[28], nchoice = 0;
      for (int k = j; k < 28; ++k)
        if (!(used[j / 4] & (1 << g[k])))
          choices[nchoice++] = k;
      if (!nchoice) {
        ok = false;
        break;
      }
      swap(g[j], g[choices[next_random() % nchoice]]);
      used[j / 4] |= 1 << g[j];
    }
    if (ok) {
      for (int i = 0; i < p.cubes; ++i)
        assert(std::count(g.begin(), g.begin() + len, i) == 3);
      for (int i = 0; i < n; ++i)
        assert(std::count(g.begin(), g.begin() + len, 10 + i) == p.test[i]);
      assert(std::count(g.begin(), g.begin() + len, 15) == p.z);
      return g;
    }
  }
}
int64_t accM[samples][modes];
constexpr int height = 26 * samples;
using Row = array<int, height>;
Row basis[height];
int rk = 0;
bool pivot(Row v, int h) {
  for (int i = 0; i < h; ++i)
    if (v[i]) {
      int v0 = v[i];
      if (!basis[i][i]) {
        for (int j = i; j < h; ++j)
          basis[i][j] = v[j] * inv[v0] % P;
        ++rk;
        return true;
      }
      for (int j = i; j < h; ++j)
        v[j] = red(v[j] - basis[i][j] * v0);
    }
  return false;
}
// Expand each cubic by its five summands. Skip repeated colours
// inside any determinant. Move each varying leg to the last position.
void contract(const Multi &pat, const Word &g, const vector<int> &permute,
              int nj) {
  int chosen = 10 + permute[0], cubes = pat.cubes;
  assert(pat.test[permute[0]] == 4 && cubes <= 8);
  int prev[10]{}, seq[7][4]{}, active[7]{}, sgn = 1;
  for (int k = 0; k < 7; ++k) {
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
  int cl[16]{};
  cl[15] = 9;
  for (int i = 1; i < int(permute.size()); ++i)
    cl[10 + permute[i]] = 4 + i;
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
    int st[12], dy[4], ns = 0, nd = 0;
    for (int i = 0; i < 7; ++i) {
      auto [a, b, c, d] = seq[i];
      if (active[i])
        dy[nd++] = i3(cl[a], cl[b], cl[c]);
      else
        st[ns++] = i4(cl[a], cl[b], cl[c], cl[d]);
    }
    for (int i = 28; i < 28 + 2 * pat.b; i += 2) {
      int u = g[i], v = g[i + 1];
      if (u == chosen && v == chosen)
        dy[nd++] = 1010;
      else if (u == chosen || v == chosen)
        dy[nd++] = 1000 + cl[u == chosen ? v : u];
      else
        st[ns++] = mpi(cl[u], cl[v]);
    }
    if (pat.f) {
      int u = g[28 + 2 * pat.b];
      if (u == chosen)
        dy[nd++] = 1011;
      else
        st[ns++] = mfr(cl[u]);
    }
    assert(nd >= 2 && nd <= 4 && ns <= 12);
    for (int i = 0; i < nj; ++i) {
      int p = sgn;
      for (int j = 0; j < ns; ++j)
        p = p * fixedM[i][st[j]] % P;
      if (!p)
        continue;
      for (int j = 0; j < cubes; ++j)
        p = p * pts2[i].q[cl[j]] % P;
      auto &dl = dynM[i];
      auto &v = accM[i];
      // At most three modular factors per signed 32-bit product.
      if (nd == 4)
        for (int t = 0; t < modes; ++t)
          v[t] += (p * dl[dy[0]][t] * dl[dy[1]][t] % P) * dl[dy[2]][t] *
                  dl[dy[3]][t];
      else if (nd == 3)
        for (int t = 0; t < modes; ++t)
          v[t] += (p * dl[dy[0]][t] * dl[dy[1]][t] % P) * dl[dy[2]][t];
      else
        for (int t = 0; t < modes; ++t)
          v[t] += p * dl[dy[0]][t] * dl[dy[1]][t];
    }
  };
  solve(solve, 0);
}
void evaluateM(Multi pat, int nj) {
  auto g = sample_graph(pat);
  for (int j = 0; j < nj; ++j)
    fill_n(accM[j], modes, 0);
  vector<int> order;
  for (int j = 0; j < int(pat.test.size()); ++j)
    order.push_back(j);
  do {
    bool ok = true;
    for (int i = 0; i < int(order.size()); ++i)
      if (pat.test[i] != pat.test[order[i]])
        ok = false;
    if (ok)
      contract(pat, g, order, nj);
  } while (next_permutation(order.begin(), order.end()));
  Row v{};
  for (int i = 0; i < nj; ++i)
    for (int k = 0; k < 26; ++k) {
      int64_t s = 0;
      for (int t = 0; t < modes; ++t)
        s += int64_t(red(accM[i][t])) * tracefree[i][t][k];
      v[26 * i + k] = red(s);
    }
  pivot(v, nj * 26);
}
void testM(Multi p, int nj, int target, int count) {
  assert(nj <= samples);
  for (auto &v : basis)
    v.fill(0);
  rk = 0;
  int i = 0;
  while (i < count && rk < target) {
    evaluateM(p, nj);
    ++i;
  }
  cout << "slots ";
  for (auto k : p.test)
    cout << k;
  cout << " f " << p.f << " samples " << nj << " graphs " << i << " rank " << rk
       << endl;
  assert(rk == target);
}
int main() {
  setup_many();
  cout << "prime " << P << " derivative" << endl;
  rng = 62270148599ULL;
  testM({6, 2, 0, 2, {4, 4, 4}}, 20, 433, 900);
  testM({5, 0, 1, 2, {4, 4, 4}}, 4, 31, 180);
  rng = 5657234ULL;
  testM({5, 1, 0, 2, {4, 4, 5}}, 20, 211, 1200);
  rng = 42323753113ULL;
  testM({4, 0, 0, 2, {4, 4, 6}}, 3, 10, 300);
  testM({4, 0, 0, 2, {4, 5, 5}}, 3, 14, 300);
  testM({4, 1, 0, 2, {4, 4, 4, 4}}, 6, 106, 650);
  testM({3, 0, 0, 2, {4, 4, 4, 5}}, 3, 21, 180);
  testM({2, 0, 0, 2, {4, 4, 4, 4, 4}}, 2, 5, 120);
  cout << "radial" << endl;
  rng = 798563404133ULL;
  testM({8, 2, 0, 0, {4, 4}}, 4, 22, 130);
  testM({7, 0, 1, 0, {4, 4}}, 3, 2, 40);
  testM({7, 1, 0, 0, {4, 5}}, 3, 8, 60);
  testM({6, 0, 0, 0, {4, 6}}, 2, 1, 40);
  testM({6, 1, 0, 0, {4, 4, 4}}, 3, 15, 60);
  testM({5, 0, 0, 0, {4, 4, 5}}, 2, 3, 50);
  testM({4, 0, 0, 0, {4, 4, 4, 4}}, 2, 3, 50);
  clear_rank();
  change_fifth();
  int i = 0;
  while (i < 60 && rank_solver.rank < 1) {
    fifth<4>({6, 5, 5, 0, 0, 0, 7, true});
    ++i;
  }
  cout << "slots 55 f 0 samples 4 graphs " << i << " rank " << rank_solver.rank
       << endl;
  assert(rank_solver.rank == 1);
}
