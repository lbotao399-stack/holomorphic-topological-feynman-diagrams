#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
const int P = 127;
int mod(long long x) { return int(x % P + P) % P; }
int inv(int x) {
  for (int i = 1; i < P; i++)
    if (mod(i * x) == 1)
      return i;
  assert(0);
}
using Vec = array<int, 4>;
using Form = array<int, 6>;
using Two = array<int, 15>;
using Pair = array<int, 2>;

using Seed = array<int, 29>;
Pair pairs[6], bpairs[15];
// Coefficients on eta_d theta_A, theta_A theta_B, eta_0 eta_1.
struct Row {
  Form a[2];
  Two b;
  bool valid;
  int both;
};
Row M[11][11][11];
Vec q[11], u[11];
int h[11], R[11][2], fac;
int D[11][11][11][11], F[11][11][11][11][11];
int dot(Vec a, Vec b) {
  int z = 0;
  for (int i = 0; i < 4; i++)
    z += a[i] * b[i];
  return mod(z);
}
int triple(Vec a, Vec b, Vec c, int i, int j, int k) {
  return a[i] * (b[j] * c[k] - b[k] * c[j]) -
         a[j] * (b[i] * c[k] - b[k] * c[i]) +
         a[k] * (b[i] * c[j] - b[j] * c[i]);
}
Vec dual(Vec a, Vec b, Vec c) {
  Vec x;
  for (int i = 0; i < 4; i++)
    x[i] = mod((i % 2 ? 1 : -1) *
               triple(a, b, c, (i + 1) % 4, (i + 2) % 4, (i + 3) % 4));
  return x;
}
void preprocess() {
  int k = 0;
  for (int i = 0; i < 4; i++)
    for (int j = i + 1; j < 4; j++)
      pairs[k++] = {i, j};
  k = 0;
  for (int i = 0; i < 6; i++)
    for (int j = i + 1; j < 6; j++)
      bpairs[k++] = {i, j};
}

struct Vector {
  int e[2];
  Form b;
};
Vector U[11][11];
void read() {
  for (int i = 0; i < 11; i++) {
    for (int &x : q[i])
      cin >> x;
    cin >> h[i];
    for (int &x : u[i])
      cin >> x;
    assert(dot(q[i], u[i]) == 0);
  }
  assert(cin);
  // signed complementary minors are the two-column Plucker matrix
  int C[6][6] = {};
  int m = -1, n = -1;
  for (int i = 0; i < 6; i++)
    for (int j = i + 1; j < 6; j++) {
      Vec v[4];
      int l = 0;
      for (int t = 0; t < 6; t++)
        if (t != i && t != j)
          v[l++] = u[t];
      C[i][j] =
          mod((1 - 2 * ((i + j - 1) % 2)) * dot(dual(v[0], v[1], v[2]), v[3]));
      C[j][i] = -C[i][j];
      if (C[i][j])
        m = i, n = j;
    }
  if (m == -1) {
    fac = 0;
    return;
  }
  fac = inv(C[m][n]);
  for (int i = 0; i < 6; i++)
    R[i][0] = C[m][i], R[i][1] = C[n][i];
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++)
      assert(mod(fac * (R[i][0] * R[j][1] - R[i][1] * R[j][0]) - C[i][j]) == 0);
  Vec units[4] = {};
  for (int i = 0; i < 4; i++)
    units[i][i] = 1;
  for (int i = 0; i < 11; i++)
    for (int j = 0; j < 11; j++) {
      for (int z = 0; z < 2; z++)
        U[i][j].e[z] = mod(R[i][z] * dot(q[j], u[i]));
      for (int t = 0; t < 6; t++) {
        auto [a, b] = pairs[t];
        U[i][j].b[t] = dot(dual(units[a], units[b], q[i]), q[j]);
      }
    }
  for (int i = 0; i < 11; i++)
    for (int j = 0; j < 11; j++)
      for (int k = 0; k < 11; k++) {
        Vec w = dual(q[i], q[j], q[k]);
        for (int t = 0; t < 11; t++)
          D[i][j][k][t] = dot(w, q[t]);
        Row &r = M[i][j][k];
        r = {};
        if (w == Vec{})
          continue;
        r.valid = true;
        for (int z = 0; z < 2; z++)
          for (int a = 0; a < 6; a++) {
            auto [v, t] = pairs[a];
            int y = R[j][z] * (u[j][v] * w[t] - u[j][t] * w[v]) -
                    R[i][z] * (u[i][v] * w[t] - u[i][t] * w[v]);
            r.a[z][a] = mod(2 * y);
          }
        Vec x;
        for (int z = 0; z < 4; z++)
          x[z] = q[j][z] - q[i][z];
        int B[6][6];
        for (int a = 0; a < 6; a++) {
          auto [v, t] = pairs[a];
          Vec A = dual(units[v], units[t], x);
          for (int b = 0; b < 6; b++) {
            auto [e, g] = pairs[b];
            B[a][b] = A[e] * w[g] - A[g] * w[e];
          }
        }
        for (int a = 0; a < 15; a++) {
          auto [v, t] = bpairs[a];
          r.b[a] = mod(B[v][t] - B[t][v]);
        }
      }
  for (int i = 0; i < 11; i++)
    for (int j = 0; j < 11; j++)
      for (int k = 0; k < 11; k++)
        for (int l = 0; l < 11; l++)
          for (int m = 0; m < 11; m++)
            F[i][j][k][l][m] = mod(h[i] * D[j][k][l][m] - h[j] * D[i][k][l][m] +
                                   h[k] * D[i][j][l][m] - h[l] * D[i][j][k][m] +
                                   h[m] * D[i][j][k][l]);
}
struct Wedge {
  int a, b, c, s;
};
vector<Wedge> terms;
void makews() {
  for (int a = 0; a < 15; a++)
    for (int b = 0; b < 15; b++)
      for (int c = 0; c < 15; c++) {
        int h = 0, s = 1;
        for (int z : {a, b, c})
          for (int i : bpairs[z]) {
            if (__builtin_parity(h >> (i + 1)))
              s = -s;
            h |= 1 << i;
          }
        if (h == 63)
          terms.push_back({a, b, c, s});
      }
  assert(terms.size() == 90);
}
// Select the two eta-linear rows and wedge the other two two-forms.
int combine(const Row &x, const Row &y, const Row &v, const Row &w) {
  Two u{};
  for (int i = 0; i < 15; i++) {
    auto [a, b] = bpairs[i];
    u[i] = mod(x.a[0][a] * y.a[1][b] - x.a[0][b] * y.a[1][a] -
               x.a[1][a] * y.a[0][b] + x.a[1][b] * y.a[0][a]);
  }
  int t = 0;
  for (auto q : terms)
    t += q.s * u[q.a] * v.b[q.b] * w.b[q.c];
  return t;
}
Row vectorrow(const Vector &x, const Vector &y) {
  Row t{};
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 6; j++)
      t.a[i][j] = mod(x.e[i] * y.b[j] - y.e[i] * x.b[j]);
  for (int i = 0; i < 15; i++) {
    auto [a, b] = bpairs[i];
    t.b[i] = mod(x.b[a] * y.b[b] - x.b[b] * y.b[a]);
  }
  t.both = mod(x.e[0] * y.e[1] - x.e[1] * y.e[0]);
  return t;
}
int tripleform(const Row &a, const Row &b, const Row &c) {
  int out = 0;
  for (auto q : terms)
    out += q.s * a.b[q.a] * b.b[q.b] * c.b[q.c];
  return mod(out);
}
// Minus the eta_0 eta_1 theta_0 ... theta_5 coefficient.
int combined(const Row &a, const Row &b, const Row &c, const Row &d,
             int &both) {
  both = mod(a.both ? a.both * tripleform(b, c, d) : 0);
  return mod(combine(a, b, c, d) + combine(a, c, b, d) + combine(a, d, b, c) +
             combine(b, c, a, d) + combine(b, d, a, c) + combine(c, d, a, b) -
             both);
}
// Enumerate the full signed orbit. Test the five-rowed minor first,
// then the three ordinary four-rowed minors, skipping zero branches.
struct Choice {
  Seed seed;
  int seq[11], at[11], stage[8], total = 0, direct = 0;
  int nv;
  void init() {
    cin >> nv;
    assert(nv == 0 || nv == 2);
    for (int j = 0; j < 29; j++) {
      if (nv == 2 && j == 2)
        continue;
      cin >> seed[j];
      assert(0 <= seed[j] && seed[j] < 11);
    }
    assert(cin);
    int mask = 0, k = 0;
    for (int i : {7, 4, 5, 6, 0, 1, 2, 3}) {
      int start = i < 4 ? 3 * i : 12 + 4 * (i - 4);
      int n = i < nv / 2 ? 2 : i < 4 ? 3 : i < 7 ? 4 : 5;
      for (int j = start; j < start + n; j++) {
        int z = seed[j];
        if (!(mask >> z & 1))
          seq[k++] = z, mask |= 1 << z;
      }
      stage[i] = k;
    }
    assert(k == 11);
  }
  void step(int k, int mask, int scale, int idx) {
    const auto &w = seed;
    while (idx < 8) {
      int i = idx == 0 ? 7 : (idx <= 3 ? idx + 3 : idx - 4);
      if (stage[i] > k)
        break;
      int t = i < 4 ? 3 * i : 12 + 4 * (i - 4);
      if (i < nv / 2) {
        idx++;
        continue;
      }
      int a = at[w[t]], b = at[w[t + 1]], c = at[w[t + 2]];
      if (i < 4) {
        if (!M[a][b][c].valid)
          return;
      } else if (i < 7)
        scale = mod(scale * D[a][b][c][at[w[t + 3]]]);
      else
        scale = mod(scale * F[a][b][c][at[w[t + 3]]][at[w[t + 4]]]);
      if (!scale)
        return;
      idx++;
    }
    if (k == 11) {
      auto row = [&](int i) -> const Row & {
        return M[at[w[i]]][at[w[i + 1]]][at[w[i + 2]]];
      };

      Row a =
          nv == 2 ? vectorrow(U[at[0]][at[w[0]]], U[at[1]][at[w[1]]]) : row(0);
      int both;
      total = mod(total + scale * combined(a, row(3), row(6), row(9), both));
      direct = mod(direct + scale * both);
      return;
    }
    for (int rest = mask; rest; rest &= rest - 1) {
      int j = __builtin_ctz(rest);
      at[seq[k]] = j;
      step(k + 1, mask ^ (1 << j), scale, idx);
    }
  }
};
int main() {
  preprocess();
  makews();
  int n;
  cin >> n;
  vector<Choice> V(n);
  for (auto &x : V)
    x.init();
  int t;
  cin >> t;
  while (t--) {
    vector<int> r(n + 1);
    assert(V.back().nv == 2);
    int count;
    cin >> count;
    while (count--) {
      int sign;
      cin >> sign;
      read();
      if (!fac)
        continue;
      for (int i = 0; i < n; i++) {
        auto &x = V[i];
        x.total = x.direct = 0;
        x.step(0, 2047, 1, 0);
        r[i] = mod(r[i] + sign * fac * x.total);
        if (i == n - 1)
          r[n] = mod(r[n] + sign * fac * (x.total + 2 * x.direct));
        else
          assert(x.direct == 0);
      }
    }
    for (int x : r)
      cout << x << ' ';
    cout << endl;
  }
}
