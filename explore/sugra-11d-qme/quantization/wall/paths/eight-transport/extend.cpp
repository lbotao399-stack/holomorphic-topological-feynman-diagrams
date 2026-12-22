// Extension tests on the symmetric cubic products.
#include "brackets.hpp"

#ifdef FIFTH
constexpr int minCharge = 5;
#else
constexpr int minCharge = 6;
#endif
int qw[70], cw[160];
void charge() {
#ifdef TWO_VERTICAL
  for (int i = 0; i < 70; i++)
    qw[i] = Q.v[i].p[3] + Q.v[i].p[4] - (Q.v[i].out >= 3);
  for (int i = 0; i < 160; i++)
    cw[i] = C.v[i].p[3] + C.v[i].p[4] - (C.v[i].out >= 3);
#else
  for (int i = 0; i < 70; i++)
    qw[i] = Q.v[i].p[4] - (Q.v[i].out == 4);
  for (int i = 0; i < 160; i++)
    cw[i] = C.v[i].p[4] - (C.v[i].out == 4);
#endif
}
int eta[916895], sigma[70][12880], eps[70][160][70];
int sym(int i, int j) {
  if (i > j)
    swap(i, j);
  return j * (j + 1) / 2 + i;
}
int q4(int a, int b, int c, int d) {
  return trid(a, b, c) + d * (d - 1) * (d - 2) * (d - 3) / 24;
}
void pair1(Row &r, int i, int j, int k, int l, int s) {
  for (auto [a, z] : QQ[i][j])
    for (auto [b, w] : QQ[k][l])
      r.emplace_back(sym(a, b), s * z * w);
}
void etaTest() {
  int n = 0;
  vector<array<int, 4>> labels;
  for (int i = 0; i < 70; i++)
    for (int j = 0; j < 160; j++)
      for (int k = 0; k < 70; k++)
        if (qw[i] + cw[j] + qw[k] >= minCharge) {
          eps[i][j][k] = n++;
          labels.push_back({i, j, k, -1});
        }
  int n0 = n;
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = j + 1; k < 70; k++)
        for (int l = k + 1; l < 70; l++)
          if (qw[i] + qw[j] + qw[k] + qw[l] >= minCharge) {
            eta[q4(i, j, k, l)] = n++;
            labels.push_back({i, j, k, l});
          }
  Sparse g(n, 512), a(70 * 315, 100000), b(12880, 100000);
  Row r;
  int h = 0;
  for (auto [i, j, k, l] : labels) {
    r.clear();
    if (l < 0) {
      for (auto [d, w] : CQ[j][k])
        r.emplace_back(i * 315 + d, w);
      int old = a.rank;
      a.add(r);
      if (a.rank > old)
        g.add({{h, 1}});
    } else {
      pair1(r, i, j, k, l, 1);
      pair1(r, i, k, j, l, -1);
      pair1(r, i, l, j, k, 1);
      int old = b.rank;
      b.add(r);
      if (b.rank > old)
        g.add({{h, 1}});
    }
    h++;
  }
  int rows = 0;
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = j + 1; k < 70; k++)
        for (int l = 0; l < 70; l++)
          if (qw[i] + qw[j] + qw[k] + qw[l] >= minCharge) {
            r.clear();
            auto term = [&](int x, int y, int z) {
              for (auto [c, v] : QQ[x][y])
                r.emplace_back(eps[l][c][z], v);
            };
            term(i, j, k);
            term(j, k, i);
            term(k, i, j);
            if (l != i && l != j && l != k) {
              array<int, 4> p = {i, j, k, l};
              sort(p.begin(), p.end());
              int s = 1;
              if (l < i)
                s = -s;
              if (l < j)
                s = -s;
              if (l < k)
                s = -s;
              r.emplace_back(eta[q4(p[0], p[1], p[2], p[3])], s);
            }
            g.add(r);
            rows++;
          }
#ifdef TWO_VERTICAL
  assert(g.rank == n && b.rank == 78 && a.rank == 135);
#else
  assert(g.rank == n && b.rank == (minCharge == 5 ? 74 : 10) &&
         a.rank == (minCharge == 5 ? 144 : 16));
#endif
  cout << "eta vars " << n - n0 << " + " << n0 << " tests " << rows
       << " jacobi " << a.rank << " in " << b.rank << " residual " << n - g.rank
       << endl;
}
void symtest() {
  int n = 0;
  vector<array<int, 3>> labels;
  for (int i = 0; i < 70; i++)
    for (int j = 0; j < 160; j++)
      for (int k = j; k < 160; k++)
        if (qw[i] + cw[j] + cw[k] >= minCharge) {
          sigma[i][sym(j, k)] = n++;
          labels.push_back({i, j, k});
        }
  Sparse g(n, 512), a(315 * 160, 100000);
  Row r;
  int h = 0;
  for (auto [i, j, k] : labels) {
    r.clear();
    for (auto [d, w] : CQ[j][i])
      r.emplace_back(160 * d + k, w);
    for (auto [d, w] : CQ[k][i])
      r.emplace_back(160 * d + j, w);
    int old = a.rank;
    a.add(r);
    if (a.rank > old)
      g.add({{h, 1}});
    h++;
  }
  int rows = 0;
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = j + 1; k < 70; k++)
        for (int l = k + 1; l < 70; l++)
          for (int m = l + 1; m < 70; m++)
            if (qw[i] + qw[j] + qw[k] + qw[l] + qw[m] >= minCharge) {
              array<int, 5> v = {i, j, k, l, m};
              r.clear();
              for (int p = 0; p < 5; p++) {
                int s = p % 2 ? -1 : 1;
                array<int, 4> t;
                int u = 0;
                for (int z = 0; z < 5; z++)
                  if (z != p)
                    t[u++] = v[z];
                auto term = [&](int a, int b, int c, int d, int g) {
                  for (auto [x, z] : QQ[a][b])
                    for (auto [y, w] : QQ[c][d])
                      r.emplace_back(sigma[v[p]][sym(x, y)], g * z * w);
                };
                term(t[0], t[1], t[2], t[3], s);
                term(t[0], t[2], t[1], t[3], -s);
                term(t[0], t[3], t[1], t[2], s);
              }
              g.add(r);
              rows++;
            }
#ifdef TWO_VERTICAL
  assert(g.rank == n && a.rank == 1164);
#else
  assert(g.rank == n && a.rank == (minCharge == 5 ? 720 : 144));
#endif
  cout << "sym vars " << n << " tests " << rows << " in " << a.rank
       << " residual " << n - g.rank << endl;
}
int main() {
  init();
  charge();
  etaTest();
  symtest();
}
