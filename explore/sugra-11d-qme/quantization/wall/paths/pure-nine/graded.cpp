// A single active row with both GL2 labels retained.
#define K 4
#define TYPE 1
#include "frame.hpp"
#include <map>
namespace five {
#include "../eight-transport/brackets.hpp"
}
int sb[70], jb[160];
int bid[160][54740];
int bvars[11];
vector<array<int, 4>> bslots[11];
vector<int> fixj[11];
// The Jacobi test fixes independent coordinates of the auxiliary B.
void jac() {
  const int array_of_ranks[5] = {20044, 4516, 672, 48, 0};
  five::init();
  for (int i = 0; i < 70; i++) {
    auto q = qb[i];
    sb[i] = five::qid[q[0]][q[1]][q[2]];
    assert(q == five::qbs[sb[i]]);
  }
  for (int i = 0; i < 160; i++) {
    auto x = cb[i];
    five::Mon m{x[0], {}};
    for (int t = 1; t < 4; t++)
      m.p[x[t]]++;
    jb[i] = five::C.ids[m.id()];
    assert(jb[i] >= 0);
  }
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = j + 1; k < 70; k++)
        for (int a = 0; a < 160; a++) {
          int g = qw[i] + qw[j] + qw[k] + cw[a];
          if (g < 5)
            continue;
          bid[jb[a]][five::trid(i, j, k)] = bvars[g]++;
          bslots[g].push_back({jb[a], i, j, k});
        }
  for (int g = 5; g <= 9; g++) {
    int m = 315 * 2415 + 12720 * 70;
    Sparse S(m, m);
    int t = 0;
    for (auto &t0 : bslots[g]) {
      int a = t0[0], i = t0[1], j = t0[2], k = t0[3];
      Row r;
      auto one = [&](int b, int c, int e, int z) {
        for (auto [d, w] : five::CQ[a][sb[b]])
          r.emplace_back(d * 2415 + five::pairid(c, e), z * w);
        for (auto [u, w] : five::QQ[sb[c]][sb[e]])
          if (u != a)
            r.emplace_back(315 * 2415 +
                               five::pairid(min(u, a), max(u, a)) * 70 + b,
                           (u < a ? z : -z) * w);
      };
      one(i, j, k, 1);
      one(j, i, k, -1);
      one(k, i, j, 1);
      int prev = S.rank;
      S.add(r);
      if (S.rank != prev)
        fixj[g].push_back(t);
      t++;
    }
    assert(S.rank == array_of_ranks[g - 5]);
  }
}
template <class F> void gen(array<int, 5> t, int j, int start, int v, F emit) {
  if (j == 5) {
    emit(t, v);
    return;
  }
  for (int a = start; a < 70 && v + (5 - j) * qw[a] >= 5; a++) {
    t[j] = a;
    gen(t, j + 1, a + 1, v + qw[a], emit);
  }
}
int main(int argc, char **argv) {
  assert(argc == 3);
  d = atoi(argv[1]);
  sym = atoi(argv[2]);
  assert(5 <= d && d <= 8 && sym >= 0 && d + sym <= 11);
  cout << "prime " << P << " d " << d << " p " << sym;
  init();
  choose();
  bases();
  Table H(0), F(1), G(2);
  Sparse h(H.vars, H.vars);
  prep(H, F, G, h);
  int xi = 0;
  for (const auto &t : H.reps) {
    int m = d + sym - t.a[0];
    for (int j = 0; j < K; j++) {
      auto q = t.q[j];
      m += (q[0] == 3) - (q[1] == 3) - (q[2] == 3);
    }
    if (m < 3)
      h.add({{xi, 1}});
    xi++;
  }

  jac();
  int nb = 0;
  int off[45];
  for (int g = 5; g <= 9; g++)
    for (auto &f : sub[g]) {
      int s = 1;
      off[basekey(f, s)] = nb;
      nb += bvars[g];
    }
  Sparse E(nb + H.vars, nb + H.vars);
  for (int g = 5; g <= 9; g++)
    for (auto &f : sub[g]) {
      int s = 1;
      int p = off[basekey(f, s)];
      for (int k : fixj[g])
        E.add({{p + k, 1}});
    }
  for (auto r : h.A)
    if (!r.empty()) {
      for (auto &j : r)
        j.first += nb;
      E.add(r);
    }

  // Keep one horizontal torus weight from each orbit of the three labels.
  auto ordered = [&](const Frame &f, const int *qs, int m, int c = -1) {
    Q v = {};
    if (f.f[3] < 3)
      v[f.f[3]]++;
    for (int i = 0; i < m; i++) {
      Q u = qb[qs[i]];
      for (int j = 0; j < 3; j++)
        if (u[j] < 3)
          v[u[j]] += j == 0 ? 1 : -1;
    }
    if (c >= 0)
      for (int j = 0; j < 3; j++)
        v[j] += five::C.weight[c][j];
    return is_sorted(v.begin(), v.end());
  };
  for (int g = 5; g <= 9; g++)
    for (auto &f : sub[g]) {
      int s = 1, o = off[basekey(f, s)], k = 0;
      for (auto &t : bslots[g]) {
        if (!ordered(f, &t[1], 3, t[0]))
          E.add({{o + k, 1}});
        k++;
      }
    }
  xi = 0;
  for (const auto &t : H.reps) {
    int qs[4];
    int k = 0;
    for (int i = 0; i < K; i++) {
      auto q = t.q[i];
      qs[k++] = qid[q[0]][q[1]][q[2]];
    }
    if (!ordered(t, qs, 4))
      E.add({{nb + xi, 1}});
    xi++;
  }

  vector<pair<array<int, 5>, int>> rows[30];
  gen({}, 0, 0, 0, [&](array<int, 5> t, int g) {
    int z = 0;
    for (int i = 0; i < 5; i++)
      for (int j = i + 1; j < 5; j++)
        z += five::QQ[sb[t[i]]][sb[t[j]]].size();
    assert(z < 30);
    rows[z].emplace_back(t, g);
  });
  // Factorization of the alternating action through the five-field bracket.
  for (auto &L : rows)
    for (auto &[t, g] : L) {
      Row b;
      for (int i = 0; i < 5; i++)
        for (int j = i + 1; j < 5; j++) {
          Q q{};
          int l = 0;
          for (int r = 0; r < 5; r++)
            if (r != i && r != j)
              q[l++] = t[r];
          int y = five::trid(q[0], q[1], q[2]);
          for (auto [a, w] : five::QQ[sb[t[i]]][sb[t[j]]]) {
            int v = bid[a][y];
            assert(v < bvars[g]);
            assert(bslots[g][v][0] == a);
            b.emplace_back(v, (i + j) % 2 ? w : -w);
          }
        }
      for (auto &f : sub[g]) {
        if (!ordered(f, t.data(), 5))
          continue;
        int s = 1, o = off[basekey(f, s)];
        Data u{};
        static_cast<Frame &>(u) = f;
        for (int i = 0; i < 5; i++)
          u.q[i] = qb[t[i]];
        Row r = b;
        for (auto &j : r)
          j.first += o;
        build(H, u, 1, r, nb);
        E.add(r);
      }
    }
  assert(E.rank == E.n);
  cout << " B " << nb << " full rank " << E.rank << endl;
}
