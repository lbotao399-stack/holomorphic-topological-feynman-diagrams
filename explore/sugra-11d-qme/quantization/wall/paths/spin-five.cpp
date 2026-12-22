// Relative five-vector differential. In the sixth Taylor momentum take t^2.
// The first five momenta and all polarizations have integral representatives.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <random>
#include <set>
#include <vector>
using namespace std;

int p;
int inv[1010];
int mod(int a) { return (a % p + p) % p; }
using Vec = array<int, 5>;
using Frame = array<Vec, 5>;
using Triple = array<int, 3>;
struct SignPerm {
  Vec perm;
  int sign;
};
vector<SignPerm> perms;
vector<Vec> graphs;
vector<pair<Triple, Triple>> tabs;
void setup() {
  Vec s{0, 1, 2, 3, 4};
  do {
    int sign = 1;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < i; ++j)
        if (s[j] > s[i])
          sign = -sign;
    perms.push_back({s, sign});
  } while (next_permutation(s.begin(), s.end()));
  set<Vec> seen;
  for (int i = 0; i < 1024; ++i) {
    Vec f;
    for (int j = 0; j < 5; ++j) {
      f[j] = (i >> (2 * j)) & 3;
      f[j] += f[j] >= j;
    }
    if (seen.count(f))
      continue;
    graphs.push_back(f);
    for (auto &b : perms) {
      Vec h;
      for (int j = 0; j < 5; ++j)
        h[b.perm[j]] = b.perm[f[j]];
      seen.insert(h);
    }
  }
  vector<Triple> cols;
  for (int i = 0; i < 5; ++i)
    for (int j = i + 1; j < 5; ++j)
      for (int k = j + 1; k < 5; ++k)
        cols.push_back({i, j, k});
  for (auto &a : cols)
    for (auto &b : cols)
      if (a[0] <= b[0] && a[1] <= b[1] && a[2] <= b[2])
        tabs.emplace_back(a, b);
  assert(tabs.size() == 50 && graphs.size() == 13 && seen.size() == 1024);
}
int det(const Frame &f) {
  int s = 0;
  for (auto &b : perms) {
    int v = b.sign;
    for (int i = 0; i < 5; ++i)
      v = v * f[i][b.perm[i]] % p;
    s += v;
  }
  return mod(s);
}
int minor3(const Vec &x, const Vec &y, const Vec &z) {
  int v = 0;
  for (int i = 0; i < 3; ++i) {
    int j = (i + 1) % 3, k = (i + 2) % 3;
    v += x[i] * ((y[j] * z[k] - y[k] * z[j]) % p);
  }
  return mod(v);
}
struct Poly {
  int a, b, c;
  Poly operator*(const Poly &q) const {
    return {a * q.a % p, (a * q.b + b * q.a) % p,
            (a * q.c + b * q.b + c * q.a) % p};
  }
  int coeff(const Poly &q) const { return (a * q.c + b * q.b + c * q.a) % p; }
};
const Poly one{1, 0, 0};
struct Elim {
  int rank = 0;
  vector<vector<int>> piv;
  vector<int> row;
  Elim(int n) : piv(n), row(n) {}
  void reduce() {
    for (int &x : row)
      x = mod(x);
    int d = row.size();
    for (int i = 0; i < d; ++i) {
      if (!row[i])
        continue;
      if (piv[i].empty()) {
        int a = inv[row[i]];
        for (int j = i; j < d; ++j)
          row[j] = row[j] * a % p;
        piv[i] = row;
        rank++;
        break;
      }
      int a = p - row[i];
      for (int j = i; j < d; ++j)
        row[j] = (row[j] + a * piv[i][j]) % p;
    }
    fill(row.begin(), row.end(), 0);
  }
};
Elim first(650), second(65), third(13);
mt19937 rng(572);
void sample() {
  array<Vec, 6> P, X;
  int M[6][6]{};
  Frame F;
  for (int i = 0; i < 6; ++i) {
    int v = 0;
    P[i][0] = rng() % p;
    for (int j = 1; j < 5; ++j) {
      P[i][j] = rng() % p;
      int u = rng() % p;
      X[i][j] = u * P[i][0] % p;
      v -= u * P[i][j];
    }
    X[i][0] = mod(v);
    if (i < 5)
      F[i] = P[i];
  }
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j)
      for (int k = 0; k < 5; ++k)
        M[i][j] = (M[i][j] + X[i][k] * P[j][k]) % p;
    assert(!M[i][i]);
  }
  int v = det(F);
  for (int k = 0; k < 5; ++k) {
    // Replace k by [5,k]. Restoring position k cancels its CE sign.
    F[k] = P[5];
    Poly d{v, det(F), 0};
    F[k] = P[k];
    Poly d4 = d * d * d * d, d5 = d4 * d;
    Poly contraction[5][5], minors[5][5][5];
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j) {
        if (i == j)
          contraction[i][j] = {0, 0, 0};
        else if (i == k)
          contraction[i][j] = {M[5][k] * M[k][j] % p, -M[k][5] * M[5][j] % p, 0};
        else
          contraction[i][j] = {M[i][j], j == k ? M[i][5] : 0, 0};
        for (int l = 0; l < 5; ++l) {
          int t = 0;
          if (i == k || j == k || l == k) {
            F[k] = P[5];
            t = minor3(F[i], F[j], F[l]);
            F[k] = P[k];
          }
          minors[i][j][l] = {minor3(F[i], F[j], F[l]), t, 0};
        }
      }
    for (auto &b : perms) {
      auto &s = b.perm;
      auto eval = [&](const Triple &z) {
        return minors[s[z[0]]][s[z[1]]][s[z[2]]];
      };
      Poly extra[50];
      for (int i = 0; i < 50; ++i)
        extra[i] = eval(tabs[i].first) * eval(tabs[i].second);
      for (int j = 0; j < 13; ++j) {
        Poly g = one;
        for (int i = 0; i < 5; ++i)
          g = g * contraction[s[i]][s[graphs[j][i]]];
        Poly x = g * d4, y = g * d5;
        // Permuting the determinant contributes sign to its power.
        for (int i = 0; i < 50; ++i)
          first.row[j * 50 + i] += b.sign * x.coeff(extra[i]);
        for (int i = 0; i < 5; ++i)
          second.row[j * 5 + i] += y.coeff({P[s[i]][0], s[i] == k ? P[5][0] : 0, 0});
        third.row[j] += y.c;
      }
    }
  }
  first.reduce();
  second.reduce();
  third.reduce();
}
int main(int argc, char **argv) {
  assert(argc == 2);
  p = atoi(argv[1]);
  assert(p == 997 || p == 1009);
  for (int i = 1; i < p; ++i)
    for (int j = 1; j < p; ++j)
      if (i * j % p == 1)
        inv[i] = j;
  setup();
  for (int i = 0; i < 439; ++i)
    sample();
  cout << first.rank << " " << second.rank << " " << third.rank << endl;
}
