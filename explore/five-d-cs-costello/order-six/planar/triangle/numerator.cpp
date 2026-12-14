// Exact four-vertex numerator via the three-point grid.  In formal mode
// keep the share monomials instead of taking simplex moments immediately.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using I = long long;
using W = __int128;
using Vec = array<int, 4>;
struct Triple {
  int i, j, k;
  array<int, 9> co;
};
struct Term {
  int i, j, k, l, s, a, b;
};
struct Graph {
  int m, p, s, n, sn;
  int C[9][4]{}, off[19][6]{}, moment[36][36]{};
  vector<Triple> triples;
  vector<Vec> bases;
  vector<Term> terms;
  vector<pair<int, int>> pairs;
  int det(Vec a) {
    Vec b{0, 1, 2, 3};
    int r = 0;
    do {
      int m = 1;
      for (int i = 0; i < 4; ++i) {
        m *= C[a[i]][b[i]];
        for (int j = 0; j < i; ++j)
          if (b[j] > b[i])
            m = -m;
      }
      r += m;
    } while (next_permutation(b.begin(), b.end()));
    if (abs(r) > 1)
      throw runtime_error("non-unimodular");
    return r;
  }
  int pair_id(int a, int b) {
    if (a < 0)
      a = 2 * m;
    if (b < 0)
      b = 2 * m;
    if (a > b)
      swap(a, b);
    for (int i = 0; i < (int)pairs.size(); i++)
      if (pairs[i] == make_pair(a, b))
        return i;
    pairs.emplace_back(a, b);
    return pairs.size() - 1;
  }
  Graph(int h) : m(h) {
    cin >> p >> s;
    n = 13 - m;
    sn = n * n;
    for (int i = 0; i < m; i++)
      for (int &c : C[i])
        cin >> c;
    for (int a = 0; a < 2 * m; a++)
      for (int j = 0; j < n; j++)
        cin >> off[a][j];
    for (int i = 0; i < sn; i++)
      for (int j = 0; j < sn; j++)
        cin >> moment[i][j];
    int len;
    cin >> len;
    while (len--) {
      int i, j, k, l, w, a, b, c, d;
      cin >> i >> j >> k >> l >> w >> a >> b >> c >> d;
      terms.push_back({i, j, k, l, w, pair_id(a, b), pair_id(c, d)});
    }
    if (!cin || m < 7 || m > 9)
      throw runtime_error("graph input");
    for (int i = 0; i < m; i++)
      for (int j = i + 1; j < m; j++)
        for (int k = j + 1; k < m; k++) {
          Triple t = {i, j, k, {}};
          for (int e = 0; e < m; e++) {
            t.co[e] = det({i, j, k, e});
            if (k < e && t.co[e])
              bases.push_back({i, j, k, e});
          }
          triples.push_back(t);
        }
  }
  bool symbolic = false;
  int var[36][36]{};
  vector<Vec> ex;
  vector<I> value(const array<int, 9> &R) {
    I U = 0, D[9][9]{};
    for (auto [i, j, k, l] : bases)
      U += R[i] * R[j] * R[k] * R[l];
    for (auto &a : triples) {
      int w = R[a.i] * R[a.j] * R[a.k];
      for (int i = 0; i < m; i++)
        if (a.co[i])
          for (int j = 0; j < m; j++)
            D[i][j] += w * a.co[i] * a.co[j];
    }
    I Y[19][6]{};
    Y[2 * m][0] = 1;
    for (int i = 0; i < 2 * m; i++)
      for (int j = 0; j < n; j++) {
        I h = U * off[i][j];
        for (int v = 0; v < m; v++)
          h -= D[i / 2][v] * R[v] * off[2 * v + (i % 2)][j];
        Y[i][j] = h;
      }
    vector<array<I, 36>> x(pairs.size());
    for (int r = 0; r < (int)pairs.size(); r++) {
      auto [a, b] = pairs[r];
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          x[r][i * n + j] = Y[a][i] * Y[b][j];
    }
    vector<W> sum(ex.size());
    for (auto [i, j, k, l, w, a, b] : terms) {
      I haf = D[i][j] * D[k][l] + D[i][k] * D[j][l] + D[i][l] * D[k][j];
      if (!haf)
        continue;
      for (int h = 0; h < sn; h++)
        if (x[a][h]) {
          if (symbolic) {
            W q = W(x[a][h]) * w * haf;
            for (int g = 0; g < sn; g++)
              if (x[b][g])
                sum[var[h][g]] += q * x[b][g];
          } else {
            I q = 0;
            for (int g = 0; g < sn; g++)
              q += x[b][g] * moment[h][g];
            sum[0] += W(x[a][h]) * q * w * haf;
          }
        }
    }
    W div = 1;
    for (int i = 0; i < m - 6; i++)
      div *= U;
    vector<I> out(sum.size());
    for (int i = 0; i < (int)out.size(); i++)
      if (sum[i]) {
        if (sum[i] % div)
          throw runtime_error("nonintegral value");
        out[i] = I(sum[i] / div * s);
        if (W(out[i]) != sum[i] / div * s)
          throw overflow_error("grid");
      }
    return out;
  }
  void interpolate(bool formal) {
    symbolic = formal;
    if (formal) {
      map<Vec, int> ids;
      for (int h = 0; h < sn; h++)
        for (int g = 0; g < sn; g++) {
          Vec u = {h / n, h % n, g / n, g % n};
          sort(u.begin(), u.end());
          auto [i, fresh] = ids.emplace(u, int(ids.size()));
          if (fresh)
            ex.push_back(u);
          var[h][g] = i->second;
        }
    } else
      ex.push_back({});

    int size = 1;
    for (int i = 1; i < m; i++)
      size *= 3;
    vector<vector<I>> grids(ex.size(), vector<I>(size));
    for (int i = 0; i < size; i++) {
      array<int, 9> R{};
      int d = i;
      for (int j = 0; j < m; j++)
        if (j != p) {
          R[j] = 1 + d % 3;
          d /= 3;
        } else
          R[j] = 1;
      auto v = value(R);
      for (int j = 0; j < (int)ex.size(); j++)
        grids[j][i] = v[j];
    }
    for (int l = 0; l < (int)ex.size(); l++) {
      auto &grid = grids[l];
      for (int t = 1; t < size; t *= 3)
        for (int j = 0; j < size; j += 3 * t)
          for (int z = j; z < j + t; z++) {
            I a = grid[z], b = grid[z + t], c = grid[z + 2 * t];
            if ((a + c) % 2)
              throw runtime_error("grid half");
            I w = (a - 2 * b + c) / 2;
            grid[z] = 2 * a - b + 2 * w;
            grid[z + t] = b - a - 3 * w;
            grid[z + 2 * t] = w;
          }
      for (int i = 0; i < size; i++)
        if (grid[i]) {
          if (formal)
            for (int k : ex[l])
              cout << k << " ";
          cout << i << " " << grid[i] << " ";
        }
    }
    if (formal)
      cout << "0 0 0 0 ";
    cout << "-1 0\n";
  }
};
int main(int argc, char **argv) {
  int m;
  while (cin >> m) {
    Graph g(m);
    g.interpolate(argc > 1);
  }
}
