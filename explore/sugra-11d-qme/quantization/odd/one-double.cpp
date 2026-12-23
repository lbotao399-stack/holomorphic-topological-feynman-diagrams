#define RANK_ONE_LAST_SHARED
#include "one-last.cpp"
#include <bit>
constexpr int J = 24;
constexpr int L = 26 * J;
Point P44[J];
int V44[J][715][26];
using Row44 = array<int, L>;
Row44 pivots[L];
int rank44 = 0;
bool add44(Row44 a) {
  for (int i = 0; i < L; ++i) {
    int c = red(a[i]);
    if (!c)
      continue;
    if (!pivots[i][i]) {
      for (int j = i; j < L; ++j)
        pivots[i][j] = red(a[j] * inv[c]);
      ++rank44;
      return true;
    }
    for (int j = i; j < L; ++j)
      a[j] = red(a[j] - pivots[i][j] * c);
  }
  return false;
}
int coord_pair[4][4];
// Precompute the quartic polynomial functional on the 26 independent
// quadratic fields killing the two traces. The first shear removes Zz.
// The four fields l_1 l_i (partial_1-z_1/z_0 partial_0) split divergence.
void setup44() {
  init();
  setup_f1();
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j) {
      coord_pair[i][j] = coord_pair[j][i] = xp.size();
      xp.push_back({i, j});
    }
  for (int j = 0; j < J; ++j) {
    auto &[q, z, R] = P44[j];
    gen_point(P44[j]);
    for (int i = 0; i < 715; ++i) {
      auto w = qp[i];
      int values[4][10]{};
      for (int m = 0; m < 5; ++m)
        for (int k = 0; k < 10; ++k) {
          auto [a, b] = xp[k];
          int coeff = 0;
          for (int u = 0; u < 4; ++u)
            for (int v = 0; v < 4; ++v)
              if (u != v) {
                int e = d(w[u], a) * d(w[v], b);
                for (int g = 0; g < 4; ++g)
                  if (g != u && g != v)
                    e *= d(w[g], m);
                coeff += e;
              }
          for (int c = 0; c < 4; ++c)
            values[c][k] += coeff * q[m] * ((m == c) - (m == 4));
        }
      int tang[4][10]{};
      for (int c = 1; c < 4; ++c)
        for (int k = 0; k < 10; ++k)
          tang[c][k] =
              red(values[c][k] - int64_t(z[c]) * inv[z[0]] * values[0][k]);
      int div[4]{};
      for (int c = 1; c < 4; ++c)
        div[c] = red(tang[1][coord_pair[1][c]] * inv[1 + (c == 1)]);
      div[0] =
          red(tang[1][coord_pair[1][0]] + int64_t(z[1]) * inv[z[0]] * div[1]);
      int r = 0;
      for (int c = 1; c < 4; ++c)
        for (int k = 0; k < 10; ++k) {
          auto [a, b] = xp[k];
          if (c == 1 && (a == 1 || b == 1))
            continue;
          int64_t h = tang[c][k] - (a == c) * div[b] - (b == c) * div[a];
          h += int64_t(z[c]) * inv[z[0]] *
               ((a == 0) * div[b] + (b == 0) * div[a]);
          V44[j][i][r++] = red(h);
        }
      assert(r == 26);
    }
  }
}
// Labels 0 through 7 supply three legs each. 8,9 supply the two
// quartic inputs. 10,11 are identical marked linear forms z.
using Gr44 = array<int, 34>;
Gr44 next44(int marked) {
  Gr44 g{};
  for (int i = 0; i < 24; ++i)
    g[i] = i / 3;
  while (true) {
    for (int i = 23; i > 0; --i)
      swap(g[i], g[next_random() % (i + 1)]);
    for (int i = 18; i < 24; ++i)
      g[i + 10] = g[i];
    for (int i = 0; i < 4; ++i)
      g[18 + i] = 8, g[22 + i] = 9;
    g[26] = 10;
    g[27] = 11;
    for (int i = 33; i > 4; --i)
      swap(g[i], g[4 + next_random() % (i - 3)]);
    if (marked)
      iter_swap(g.begin() + 3, find(g.begin() + 4, g.end(), marked));
    bool ok = true;
    for (int t = 0; t < 28; t += 4)
      for (int i = t; i < t + 4; ++i)
        for (int j = t; j < i; ++j)
          if (g[i] == g[j] || (g[i] >= 10 && g[j] >= 10))
            ok = false;
    for (int i = 28; i < 34; i += 2)
      if ((g[i] >= 10 && g[i + 1] >= 10) || (g[i] == g[i + 1] && g[i] < 8))
        ok = false;

    if (ok) {
      int label[8];
      fill_n(label, 8, -1);
      int k = 0;
      for (auto &i : g)
        if (i < 8) {
          if (label[i] < 0)
            label[i] = k++;
          i = label[i];
        }
      return g;
    }
    for (int i = 0; i < 24; ++i)
      g[i] = i / 3;
  }
}
int64_t sums[J][715]{};
int BR[J][7][7]{}, power44[J][5]{};
// R is extended by two extra forms: l_0+c l_2 (index 5), z (index 6).
void extra() {
  for (int j = 0; j < J; ++j) {
    auto &R = BR[j];
    const int c = pick();
    power44[j][0] = 1;
    for (int k = 1; k < 5; ++k)
      power44[j][k] = power44[j][k - 1] * c % P;
    for (int i = 0; i < 5; ++i)
      for (int k = 0; k < 5; ++k)
        R[i][k] = P44[j].R[i][k];
    for (int i = 0; i < 5; ++i)
      R[5][i] = R[i][5] = red(R[0][i] + c * R[2][i]);
    R[5][5] = red(R[5][0] + c * R[5][2]);
    for (int i = 0; i < 6; ++i) {
      int t = 0;
      for (int k = 0; k < 4; ++k)
        t += P44[j].z[k] * R[i][k];
      R[i][6] = R[6][i] = red(t);
    }
  }
}
template <bool broad> void basis44(const Gr44 &g) {
  constexpr int begin = broad ? 21 : 0, end = broad ? 24 : 21;
  // Both orderings of the quartic slots. 'slot' is polarized against ZQ.
  for (int slot = 8; slot <= 9; ++slot) {
    int cell[7][4]{}, na = 0, nb = 4 - count(g.begin() + 28, g.end(), slot),
                      signslot = 1;
    int nmarks = 0;
    int marks[6]{};
    for (int i = 28; i < 34; ++i)
      if (g[i] == slot)
        marks[i - 28] = ++nmarks;
    // Move each polarized leg to the end of its determinant.
    for (int i = 0; i < 28; i += 4) {
      auto a = array<int, 4>{g[i], g[i + 1], g[i + 2], g[i + 3]};
      bool mark = find(a.begin(), a.end(), slot) != a.end();
      if (mark && ((find(a.begin(), a.end(), slot) - a.begin()) % 2 == 0))
        signslot = -signslot;
      int j = mark ? na++ : nb++;
      int k = 0;
      for (int v : a)
        if (v != slot)
          cell[j][k++] = v;
    }
    bool initial = g[3] >= 8, f0 = count(g.begin() + 28, g.end(), 10),
         f1 = count(g.begin() + 28, g.end(), 11);
    // In the last three samples expand the second input (l_0+c l_2)^4.
    int wc = 0;
    if (broad)
      for (int i = 0; i < 7; ++i)
        for (int k = 0; k < (i < na ? 3 : 4); ++k)
          if (cell[i][k] == 17 - slot)
            cell[i][k] = 12 + wc++;
    for (int i = 0; i < (initial ? 3125 : 625); ++i) {
      int x = i;
      array<int, 12> w{0, 1, 2, 3};
      for (int t = initial ? 3 : 4; t < 8; ++t) {
        w[t] = x % 5;
        x /= 5;
      }
      bool good = true;
      for (int h = 0; h < 7; ++h) {
        int mask = 0;
        for (int k = 0; k < (h < na ? 3 : 4); ++k) {
          int v = cell[h][k];
          if (v >= 8)
            continue;
          int bit = 1 << w[v];
          if (mask & bit) {
            good = false;
            break;
          }
          mask |= bit;
        }
        if (!good)
          break;
      }
      if (!good)
        continue;
      for (auto &p : perm) {
        if (initial && p[3] > p[4])
          continue;
        array<int, 16> z{};
        for (int u = 0; u < 8; ++u)
          z[u] = p[w[u]];
        z[10] = z[11] = 6;
        z[8] = z[9] = broad ? 5 : 2;
        for (int bc = 0; bc < (1 << wc); ++bc) {
          for (int k = 0; k < wc; ++k)
            z[12 + k] = 2 * ((bc >> k) & 1);
          bool pass = true;
          for (int h = 0; h < 7; ++h) {
            int mask = 0;
            for (int k = 0; k < (h < na ? 3 : 4); ++k) {
              int v = cell[h][k];
              if (v == 10 || v == 11)
                continue;
              int bit = 1 << z[v];
              if (mask & bit) {
                pass = false;
                break;
              }
              mask |= bit;
            }
            if (!pass)
              break;
          }
          if (!pass)
            continue;
          int base[J]{};
          int parity = signslot;
          for (int t = begin; t < end; ++t) {
            auto &q = P44[t].q;
            auto &R = BR[t];
            int h = parity;
            for (int k = 0; k < 8; ++k)
              h = h * q[z[k]] % P;
            for (int k = 28; k < 34; k += 2)
              if (g[k] != slot && g[k + 1] != slot)
                h = h * R[z[g[k]]][z[g[k + 1]]] % P;

            if (broad)
              h = h * power44[t][popcount(static_cast<unsigned>(bc))] % P;
            base[t] = h;
          }
          for (int q0 = 0; q0 < (f0 ? 1 : 4); ++q0)
            for (int q1 = 0; q1 < (f1 ? 1 : 4); ++q1) {
              z[10] = f0 ? 6 : q0;
              z[11] = f1 ? 6 : q1;
              int sign = 1;
              for (int h = na; h < 7; ++h)
                sign *= static_det[z[cell[h][0]]][z[cell[h][1]]][z[cell[h][2]]]
                                  [z[cell[h][3]]];
              if (!sign)
                continue;
              Quad d{};
              for (int h = 0; h < na; ++h) {
                int a = z[cell[h][0]], b = z[cell[h][1]], c = z[cell[h][2]];
                sign *= sign_d[a][b][c];
                d[h] = pair_d[a][b][c];
              }
              if (!sign)
                continue;
              // Polarized legs in R pairs use coordinate projections
              // d_{k,4}, obtained from the complementary determinant triple.
              for (int digits = 0; digits < (1 << (2 * nmarks)); ++digits) {
                int A[5]{};
                for (int i = 1; i <= nmarks; ++i) {
                  int kk = A[i] = (digits >> (2 * (i - 1))) & 3;
                  d[na + i - 1] =
                      pair_d[(kk + 1) % 4][(kk + 2) % 4][(kk + 3) % 4];
                }
                int b = qi_fast[qidx(d)];
                for (int t = begin; t < end; ++t) {
                  auto &c = P44[t].z;
                  int value = sign * base[t] * (f0 ? 1 : c[q0]) % P *
                              (f1 ? 1 : c[q1]) % P;
                  for (int e = 0; e < 6; e += 2)
                    if (marks[e] || marks[e + 1]) {
                      int a = marks[e] ? A[marks[e]] : z[g[e + 28]],
                          b = marks[e + 1] ? A[marks[e + 1]] : z[g[e + 29]];
                      value = value * BR[t][a][b] % P;
                    }
                  sums[t][b] += value;
                }
              }
            }
        }
      }
    }
  }
}
void eval44(const Gr44 &g) {
  for (auto &s : sums)
    fill_n(s, 715, 0);
  basis44<false>(g);
  basis44<true>(g);
  Row44 v{};
  for (int t = 0; t < J; ++t) {
    int64_t out[26]{};
    for (int i = 0; i < 715; ++i)
      if (sums[t][i])
        for (int r = 0; r < 26; ++r)
          out[r] += sums[t][i] * V44[t][i][r];
    for (int r = 0; r < 26; ++r)
      v[t * 26 + r] = red(out[r]);
  }
  add44(v);
}
// The radial test has no marked z and only one quartic slot.
void radial44() {
  auto g = make<10, 3, 4, 3>();
  int64_t coeff[N][715]{};
  colours<10, 3, 4, 3>(g, [&](int j, int h, auto r, int, int) {
    coeff[j][qi_fast[qidx(r)]] += h;
  });
  Row44 v{};
  for (int t = 0; t < N; ++t) {
    int64_t out[26]{};
    for (int i = 0; i < 715; ++i)
      if (coeff[t][i])
        for (int r = 0; r < 26; ++r)
          out[r] += coeff[t][i] * V44[t][i][r];
    for (int r = 0; r < 26; ++r)
      v[t * 26 + r] = red(out[r]);
  }
  add44(v);
}
int main() {
  setup44();
  extra();
  // The listed later assignments complete the rank of the initial sample.
  int later[]{549, 656, 708, 719, 722, 724,  729,
              797, 821, 871, 933, 982, 1005, 1175};
  for (int i = 1; i <= 1175; ++i) {
    auto g = next44(i > 950 ? 8 : i > 700 ? 10 : 0);
    if (i <= 540 || binary_search(begin(later), end(later), i))
      eval44(g);
    if (i == 540 || i == 700 || i == 950 || i == 1175)
      cout << "prime " << P << " through " << i << " quartic_pair_rank "
           << rank44 << endl;
  }
  assert(rank44 == 486);
  for (auto &v : pivots)
    v.fill(0);
  rank44 = 0;
  for (int i = 0; i < N; ++i)
    X[i] = P44[i];
  for (int i = 0; i < 45; ++i)
    radial44();
  cout << "radial_rank " << rank44 << endl;
  assert(rank44 == 9);
}
