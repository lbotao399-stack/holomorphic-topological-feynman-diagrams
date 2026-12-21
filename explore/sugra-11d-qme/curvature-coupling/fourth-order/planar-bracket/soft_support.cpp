// Two contributions to the cubic soft numerator in a basis adapted to the
// fixed-current tangent space. For n=4,6 every accumulation before reduction
// modulo p fits in a signed 64-bit integer.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using I = long long;
constexpr I p = 1000003;
I red(I x) {
  x %= p;
  return x < 0 ? x + p : x;
}
I inverse(I x) {
  assert(red(x));
  I z = 1;
  for (int b = p - 2; b; b >>= 1, x = red(x * x))
    if (b & 1)
      z = red(z * x);
  return z;
}
using Vec = array<I, 40>;
using Mat = array<Vec, 40>;
// Reduced row echelon form, first m columns eligible to pivot.
vector<int> eliminate(Mat &M, int n, int m, int W) {
  int r = 0;
  vector<int> piv;
  for (int j = 0; j < m && r < n; j++) {
    int h = r;
    while (h < n && !red(M[h][j]))
      h++;
    if (h == n)
      continue;
    swap(M[r], M[h]);
    I w = inverse(M[r][j]);
    for (int k = j; k < W; k++)
      M[r][k] = red(M[r][k] * w);
    for (int i = 0; i < n; i++)
      if (i != r && M[i][j]) {
        w = M[i][j];
        for (int k = j; k < W; k++)
          M[i][k] = red(M[i][k] - M[r][k] * w);
      }
    piv.push_back(j);
    r++;
  }
  return piv;
}
vector<int> complement(vector<int> a, int n) {
  vector<int> b;
  for (int j = 0; j < n; j++)
    if (find(a.begin(), a.end(), j) == a.end())
      b.push_back(j);
  return b;
}
I determinant(Mat M, int n) {
  I z = 1;
  for (int j = 0; j < n; j++) {
    int h = j;
    while (h < n && !red(M[h][j]))
      h++;
    assert(h < n);
    if (h != j) {
      swap(M[j], M[h]);
      z = red(-z);
    }
    z = red(z * M[j][j]);
    I w = inverse(M[j][j]);
    for (int i = j + 1; i < n; i++) {
      I a = red(M[i][j] * w);
      for (int k = j; k < n; k++)
        M[i][k] = red(M[i][k] - a * M[j][k]);
    }
  }
  return z;
}
bool inv(Mat M, int n, Mat &out) {
  for (int i = 0; i < n; i++)
    M[i][n + i] = 1;
  auto piv = eliminate(M, n, n, 2 * n);
  if ((int)piv.size() < n)
    return false;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      out[i][j] = M[i][n + j];
  return true;
}
Mat mul(const Mat &a, const Mat &b, int n) {
  Mat c{};
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      I s = 0;
      for (int k = 0; k < n; k++)
        s += a[i][k] * b[k][j];
      c[i][j] = red(s);
    }
  return c;
}
vector<pair<int, int>> match;
int sgn(const vector<int> &a) {
  int s = 1;
  for (int i = 0; i < (int)a.size(); i++)
    for (int j = 0; j < i; j++)
      if (a[i] < a[j])
        s = -s;
  return s;
}
int decode(const vector<int> &x) {
  int v = 0;
  for (int i = (int)x.size() - 1; i >= 0; i--)
    v = v * 8 + x[i];
  return v;
}
// Cycle pairings, followed by ordered tangent pairings for the exterior
// product.
void init(int n) {
  vector<int> a;
  for (int i = 0; i < n; i++)
    a.push_back(i);
  vector<vector<int>> cyc, edge;
  do {
    bool ok = true;
    for (int k = 0; k < n; k += 2)
      if (a[k] > a[k + 1])
        ok = false;
    if (!ok)
      continue;
    edge.push_back(a);
    for (int k = 2; k < n; k += 2)
      if (a[k] < a[k - 2])
        ok = false;
    if (ok)
      cyc.push_back(a);
  } while (next_permutation(a.begin(), a.end()));
  match.clear();
  for (auto x : cyc)
    for (auto y : edge)
      match.push_back({(decode(x) + 1) * sgn(x) * sgn(y), decode(y)});
}
template <int n> struct Graph {
  static constexpr int m = 3 * n;
  static constexpr int nv = 2 * n + 1;
  array<int, m> a, b;
  Mat C{}, Y{}, V{}, G{}, U{}, S{};
  Vec t{};
  array<Mat, 2 * n> D;
  Mat O[2 * n][2 * n];
  Mat skew[2 * n];
  I pf(Vec x) {
    I ans = 0;
    for (auto [A, B] : match) {
      int X = abs(A) - 1, Y = B;
      I v = 1;
      for (int j = 0; j < n; j += 2) {
        int a = X & 7, b = (X >> 3) & 7, i = x[Y & 7], h = x[(Y >> 3) & 7];
        v = v * O[i][h][a][b] % p;
        X >>= 6;
        Y >>= 6;
      }
      ans += A < 0 ? -v : v;
    }
    return red(ans);
  }
  // Ground at the last hard input. C is a fundamental cycle basis.
  bool prepare() {
    Mat R{}, P{};
    for (int e = 0; e < m; e++) {
      R[a[e]][e] = 1;
      R[b[e]][e] = -1;
      I w = inverse(t[e]);
      P[a[e]][a[e]] += w;
      P[b[e]][b[e]] += w;
      P[a[e]][b[e]] -= w;
      P[b[e]][a[e]] -= w;
    }
    for (int i = 0; i < nv; i++)
      P[i][nv - 1] = 0;
    if (!inv(P, nv - 1, V))
      return false;
    auto piv = eliminate(R, nv - 1, m, m);
    auto rest = complement(piv, m);
    for (int h = 0; h < n; h++) {
      C[h][rest[h]] = 1;
      for (int k = 0; k < nv - 1; k++)
        C[h][piv[k]] = red(-R[k][rest[h]]);
    }
    for (int e = 0; e < m; e++) {
      for (int k = 0; k < 2; k++)
        Y[k][e] =
            red((V[a[e]][nv - 3 + k] - V[b[e]][nv - 3 + k]) * inverse(t[e]));
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          G[i][j] = red(G[i][j] + red(t[e] * C[i][e]) * C[j][e]);
    }
    if (!inv(G, n, U))
      return false;
    // Columns of the new tangent basis, stored as rows of S.
    // First n-1 vertical vectors, then 2n coordinate lifts.
    Mat L{};
    for (int i = 0; i < 2 * n; i++) {
      for (int e = 1; e < m; e++)
        L[i][e - 1] = red(Y[i / n][e] * C[i % n][e]);
      L[i][m - 1 + i] = 1;
    }
    piv = eliminate(L, 2 * n, m - 1, m - 1 + 2 * n);
    if (piv.size() != 2 * n)
      return false;
    rest = complement(piv, m - 1);
    for (int i = 0; i < n - 1; i++) {
      S[i][1 + rest[i]] = 1;
      for (int j = 0; j < 2 * n; j++)
        S[i][1 + piv[j]] = red(-L[j][rest[i]]);
    }
    for (int i = 0; i < 2 * n; i++)
      for (int j = 0; j < 2 * n; j++)
        S[n - 1 + i][1 + piv[j]] = L[j][m - 1 + i];
    return true;
  }
  bool calc(int q, int r, I &vertex, I &column) {
    Vec X{}, phi{}, delta{}, Z{};
    for (int v = 0; v < nv; v++)
      phi[v] = red(V[v][nv - 3] * r - V[v][nv - 2] * q);
    Mat K{};
    for (int e = 0; e < m; e++) {
      X[e] = red(q * Y[1][e] - r * Y[0][e]);
      assert(red(phi[b[e]] - phi[a[e]] - t[e] * X[e]) == 0);
      I w = red(red((phi[a[e]] + phi[b[e]]) * t[e]) * inverse(2));
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          K[i][j] = red(K[i][j] + red(w * C[i][e]) * C[j][e]);
    }
    Mat R = mul(K, U, n);
    I product = 1;
    for (int v = 0; v < nv; v++) {
      vector<int> edges;
      for (int e = 0; e < m; e++)
        if (v == a[e] || v == b[e])
          edges.push_back(e);
      int i = edges[0], j = edges[1];
      int s = (a[i] == v ? 1 : -1) * (a[j] == v ? 1 : -1);
      Z[v] = red(s * (Y[0][i] * Y[1][j] - Y[0][j] * Y[1][i]));
      if (!Z[v])
        return false;
      product = red(product * Z[v]);
      Vec l{};
      for (int k = 0; k < n; k++)
        l[k] = red(s * (C[k][i] * X[j] - C[k][j] * X[i]));
      for (int k = 0; k < n; k++) {
        I w = phi[v] * l[k];
        for (int h = 0; h < n; h++)
          w -= R[k][h] * l[h];

        delta[k] = red(delta[k] + red(w) * inverse(Z[v]));
      }
    }
    // Only the n-1 verticals and n lifts along Q enter rho.
    for (int h = 0; h < 2 * n - 1; h++) {
      D[h] = {};
      for (int e = 1; e < m; e++) {
        I t = h < n - 1 ? S[h][e] : red(q * S[h][e] + r * S[h + n][e]);
        for (int i = 0; i < n; i++)
          for (int j = 0; j < n; j++)
            D[h][i][j] = red(D[h][i][j] + red(t * C[i][e]) * C[j][e]);
      }
      Mat W = mul(R, D[h], n);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          skew[h][i][j] = red(W[i][j] - W[j][i]);
      W = mul(D[h], U, n);
      for (int f = 0; f < h; f++) {
        Mat B = mul(W, D[f], n);
        for (int i = 0; i < n; i++)
          for (int j = 0; j < n; j++)
            O[f][h][i][j] = red(B[j][i] - B[i][j]);
      }
    }
    // Pfaffian on the verticals and one lift, then with two lifts.
    Vec A{}, basis{};
    for (int k = 0; k < n - 1; k++)
      basis[k] = k;
    I a0 = 0, b0 = 0;
    for (int i = 0; i < n; i++) {
      basis[n - 1] = n - 1 + i;
      A[i] = pf(basis);
      a0 = red(a0 - A[i] * delta[i]);
    }
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        basis[n - 1] = n - 1 + i;
        basis[n] = n - 1 + j;
        for (int m = 0; m <= n; m++) {
          Vec list{};
          int k = 0;
          for (int h = 0; h <= n; h++)
            if (h != m)
              list[k++] = basis[h];
          I val = m == n ? A[i] : (m == n - 1 ? A[j] : pf(list));
          b0 = red(b0 + (m % 2 ? -1 : 1) * val * skew[basis[m]][i][j]);
        }
      }
    vertex = red(vertex + product * a0);
    column = red(column + product * b0);
    return true;
  }
  void run(int id, int typ) {
    I vertex = 0, column = 0;
    if (!prepare() || !calc(-2, -1, vertex, column) ||
        !calc(1, -1, vertex, column) || !calc(1, 2, vertex, column)) {
      cout << id << " " << typ << " invalid\n";
      return;
    }
    // Undo the basis determinant and restore U, the projective pivot
    // and each -1/2 to compare the sum to the original graph.
    Mat H{};
    for (int i = 0; i < m - 1; i++)
      for (int j = 0; j < m - 1; j++)
        H[i][j] = S[i][j + 1];
    I factor = red(determinant(H, m - 1) * t[0]);
    I d = determinant(G, n);
    factor = red(red(factor * d) * d);
    for (int i = 0; i < n / 2; i++)
      factor = red(factor * (-2));
    cout << id << " " << typ << " " << vertex << " " << column << " "
         << red(vertex + column) << " "
         << (column ? red(vertex * inverse(column)) : 0) << " "
         << red((vertex + column) * inverse(factor));
    for (int i = 0; i < n; i++)
      for (int j = 0; j < m; j++)
        cout << " " << (C[i][j] == p - 1 ? -1 : C[i][j]);
    cout << "\n";
  }
};
template <int n> void compute(int nt) {
  init(n);
  int k, typ;
  while (cin >> k >> typ) {
    Graph<n> g{};
    for (int e = 0; e < 3 * n; e++) {
      cin >> g.a[e] >> g.b[e];
      assert(cin && 0 <= g.a[e] && g.a[e] <= 2 * n && 0 <= g.b[e] &&
             g.b[e] <= 2 * n);
      g.t[e] = nt > 0 ? nt * (e + 1) : red((e + 1) * (e + 31) * 7093 + 17);
    }
    g.run(k, typ);
  }
}
int main(int argc, char **argv) {
  assert(argc == 3);
  int n = atoi(argv[1]);
  int nt = atoi(argv[2]);
  assert((n == 4 && nt == 4) || (n == 6 && nt == 0));
  if (n == 4)
    compute<4>(nt);
  else
    compute<6>(nt);
}
