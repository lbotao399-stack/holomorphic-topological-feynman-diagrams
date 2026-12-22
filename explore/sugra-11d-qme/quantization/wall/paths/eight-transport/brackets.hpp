// Homogeneous divergence-free fields, their brackets and frame derivatives.
#pragma once
#include "residual.hpp"
#include <map>
#include <numeric>
using W = array<int, 4>;
W operator+(W a, W b) {
  for (int i = 0; i < 4; i++)
    a[i] += b[i];
  return a;
}
W unit(int i) {
  W w{};
  if (i < 4)
    w[i] = 1;
  return w;
}
struct Mon {
  int out;
  array<int, 5> p;
  W weight() const {
    W w = unit(out);
    for (int i = 0; i < 4; i++)
      w[i] -= p[i];
    return w;
  }
  int id() const {
    int z = out;
    for (int i : p)
      z = z * 6 + i;
    return z;
  }
};
// Remove one monomial per divergence coefficient. Clear denominators in each
// degree.
struct Basis {
  int deg;
  vector<Mon> v;
  vector<W> weight;
  int ids[5 * 7776];
  vector<vector<pair<Mon, int>>> terms;
  void make(Mon x, int k, int l) {
    if (k) {
      for (int j = l; j < 5; j++) {
        x.p[j]++;
        make(x, k - 1, j);
        x.p[j]--;
      }
      return;
    }
    int a = x.out, r = x.p[a];
    vector<pair<Mon, int>> z;
    int fac = deg == 2 ? 2 : deg == 3 ? 6 : 12;
    z.emplace_back(x, fac);
    if (r > 0) {
      auto y = x;
      y.p[a]--;
      int j = 0;
      while (!y.p[j])
        j++;
      if (j == a)
        return;
      y.p[j]++;
      y.out = j;
      assert((fac * r) % y.p[j] == 0);
      z.emplace_back(y, -fac * r / y.p[j]);
    }
    ids[x.id()] = v.size();
    v.push_back(x);
    weight.push_back(x.weight());
    terms.push_back(z);
  }
  Basis(int d) : deg(d) {
    fill(ids, ids + 5 * 7776, -1);
    for (int i = 0; i < 5; i++)
      make(Mon{i, {}}, d, 0);
  }
};
Basis Q(2), C(3), D(4);
int qid[5][5][5];
vector<array<int, 3>> qbs;
Row QQ[70][70], CQ[160][70], act[5][70];
void compact(Row &r) {
  sort(r.begin(), r.end());
  int m = 0;
  for (int i = 0; i < int(r.size());) {
    int z = r[i].first, u = 0;
    while (i < int(r.size()) && r[i].first == z)
      u += r[i++].second;
    if (u)
      r[m++] = {z, u};
  }
  r.resize(m);
}
void bracket(Basis &a, int i, Basis &b, int j, Basis &c, Row &r) {
  auto term = [&](Mon u, Mon v, int g) {
    int z = v.p[u.out];
    if (!z)
      return;
    for (int h = 0; h < 5; h++)
      v.p[h] += u.p[h];
    v.p[u.out]--;
    int k = c.ids[v.id()];
    if (k >= 0)
      r.emplace_back(k, g * z);
  };
  for (auto &[x, w] : a.terms[i])
    for (auto &[y, v] : b.terms[j]) {
      term(x, y, w * v);
      term(y, x, -w * v);
    }
  compact(r);
}
void init() {
  for (int i = 1; i < P; i++)
    inv[i] = i == 1 ? 1 : P - P / i * inv[P % i] % P;
  assert(Q.v.size() == 70 && C.v.size() == 160 && D.v.size() == 315);
  for (int i = 0; i < 70; i++)
    for (int j = 0; j < 70; j++)
      bracket(Q, i, Q, j, C, QQ[i][j]);
  for (int i = 0; i < 160; i++)
    for (int j = 0; j < 70; j++)
      bracket(C, i, Q, j, D, CQ[i][j]);
  for (int i = 0; i < 70; i++) {
    auto x = Q.v[i];
    array<int, 3> u = {x.out};
    int k = 1;
    for (int j = 0; j < 5; j++)
      for (int t = 0; t < x.p[j]; t++)
        u[k++] = j;
    qbs.push_back(u);
    qid[u[0]][u[1]][u[2]] = qid[u[0]][u[2]][u[1]] = i;
    for (int j = 0; j < 5; j++) {
      auto &r = act[j][i];
      for (auto &[g, z] : Q.terms[i]) {
        Mon y = g;
        if (y.out == j) {
          y.out = 4;
          int s = Q.ids[y.id()];
          if (s >= 0)
            r.emplace_back(s, z);
        }
        y = g;
        if (y.p[4] > 0) {
          int w = -y.p[4] * z;
          y.p[4]--;
          y.p[j]++;
          int s = Q.ids[y.id()];
          if (s >= 0)
            r.emplace_back(s, w);
        }
      }
      compact(r);
    }
  }
}
int pairid(int i, int j) {
  assert(i < j);
  return i + j * (j - 1) / 2;
}
int trid(int i, int j, int k) {
  return pairid(i, j) + k * (k - 1) * (k - 2) / 6;
}
// Horizontal torus weight spaces of the third restriction.
struct Space {
  using A = array<int, 5>;
  vector<A> out, h, u, v, b, t, y;
};
map<W, Space> weights;
bool first(W w) { return is_sorted(w.begin(), w.end()); }
void blocks() {
  for (int f = 0; f < 4; f++) {
    W e = unit(f);
    for (int i = 0; i < 70; i++) {
      W a = e + Q.weight[i];
      for (int j = i + 1; j < 70; j++) {
        W b = a + Q.weight[j];
        if (first(b))
          weights[b].u.push_back({f, i, j});
        for (int k = j + 1; k < 70; k++) {
          W c = b + Q.weight[k];
          if (first(c))
            weights[c].h.push_back({f, i, j, k});
          for (int l = k + 1; l < 70; l++) {
            W d = c + Q.weight[l];
            if (first(d))
              weights[d].out.push_back({f, i, j, k, l});
          }
        }
        for (int k = 0; k < 160; k++) {
          W c = b + C.weight[k];
          if (first(c))
            weights[c].b.push_back({f, k, i, j});
        }
      }
      for (int k = 0; k < 160; k++) {
        W c = a + C.weight[k];
        if (first(c))
          weights[c].v.push_back({f, k, i});
      }
      for (int k = 0; k < 315; k++) {
        W c = a + D.weight[k];
        if (first(c))
          weights[c].t.push_back({f, k, i});
      }
    }
    for (int i = 0; i < 160; i++)
      for (int j = i + 1; j < 160; j++) {
        W c = e + C.weight[i] + C.weight[j];
        if (first(c))
          weights[c].y.push_back({f, i, j});
      }
  }
}
int iu[4][2415], ih[4][54740], iv[4][160][70], ib[4][160][2415], it[4][315][70],
    iy[4][12720];
void indices(Space &S) {
  int k = 0;
  for (auto [f, i, j, a, b] : S.u)
    iu[f][pairid(i, j)] = k++;
  for (auto [f, i, j, a, b] : S.v)
    iv[f][i][j] = k++;
  k = 0;
  for (auto [f, i, j, a, b] : S.t)
    it[f][i][j] = k++;
  for (auto [f, i, j, a, b] : S.y)
    iy[f][pairid(i, j)] = k++;
  k = 0;
  for (auto [f, c, i, j, b] : S.b)
    ib[f][c][pairid(i, j)] = k++;
  for (auto [f, i, j, l, b] : S.h)
    ih[f][trid(i, j, l)] = k++;
}
template <int n> void place(Row &r, int f, array<int, 3> q, int z) {
  for (int j = 1; j < n; j++) {
    for (int i = j; i > 0; i--) {
      if (q[i] == q[i - 1])
        return;
      if (q[i] > q[i - 1])
        break;
      z = -z;
      swap(q[i], q[i - 1]);
    }
  }
  if (n == 1)
    r.emplace_back(f * 70 + q[0], z);
  else if (n == 2)
    r.emplace_back(iu[f][pairid(q[0], q[1])], z);
  else
    r.emplace_back(ih[f][trid(q[0], q[1], q[2])], z);
}
template <int n, class F>
void moveq(array<int, 3> q, int j, int w, int d, F emit) {
  if (j == 4)
    emit(q, 2 * d * w);
  for (int k = 0; k < n; k++)
    for (auto [h, z] : act[j][q[k]]) {
      auto p = q;
      p[k] = h;
      emit(p, w * z);
    }
}
// Apply the active-row operator to n inserted quadratics.
template <int n>
void diff(Row &r, int f, int x, array<int, 3> q, int z, int d) {
  auto mon = [&](int a, int b, int c, int w) {
    if (a == 4) {
      auto emit = [&](auto h, int v) { place<n>(r, f, h, v); };
      moveq<n>(q, c, w, d, [&](auto h, int v) { moveq<n>(h, b, v, d, emit); });
      if (a == b)
        moveq<n>(q, c, -2 * w, d, emit);
    } else {
      auto emit = [&](auto h, int v) { place<n>(r, a, h, v); };
      if (f == b)
        moveq<n>(q, c, -2 * w, d, emit);
      if (f == c)
        moveq<n>(q, b, -2 * w, d, emit);
    }
  };
  auto [a, b, c] = qbs[x];
  mon(a, b, c, 2 * z);
  if (a == b)
    mon(c, c, c, -z);
  if (a == c)
    mon(b, b, b, -z);
}
template <int n> void row(const Space::A &a, int d, Row &r) {
  int f = a[0];
  r.clear();
  for (int i = 1; i <= n + 1; i++) {
    array<int, 3> q{};
    int k = 0;
    for (int j = 1; j <= n + 1; j++)
      if (j != i)
        q[k++] = a[j];
    diff<n>(r, f, a[i], q, i % 2 ? 1 : -1, d);
    for (int j = i + 1; j <= n + 1; j++) {
      int l = 0;
      array<int, 2> p{};
      for (int h = 1; h <= n + 1; h++)
        if (h != i && h != j)
          p[l++] = a[h];
      int s = (i + j) % 2 ? 1 : -1;
      for (auto [c, z] : QQ[a[i]][a[j]]) {
        int u = n == 1   ? 280 + 160 * f + c
                : n == 2 ? iv[f][c][p[0]]
                         : ib[f][c][pairid(p[0], p[1])];
        r.emplace_back(u, s * z);
      }
    }
  }
}
void jacobi(const Space::A &a, Row &r) {
  auto [f, c, i, j, k] = a;
  r.clear();
  for (auto [d, z] : CQ[c][i])
    r.emplace_back(it[f][d][j], z);
  for (auto [d, z] : CQ[c][j])
    r.emplace_back(it[f][d][i], -z);
  for (auto [d, z] : QQ[i][j])
    if (d != c)
      r.emplace_back(iy[f][pairid(min(c, d), max(c, d))], d < c ? z : -z);
}
