// Integer proof of the four wave differential via all five-polarization
// components.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <iostream>
using namespace std;
using I = long long;
using V = array<I, 3>;
using U = array<I, 2>;
using Ans = array<I, 4>;
struct Wave {
  int k;
  V p, r;
  U u;
};
constexpr int X = 0, A = 1, O = 2;
Ans tensor[5][5][6][6][6][6];
I dot(V v, V w) { return v[0] * w[0] + v[1] * w[1] + v[2] * w[2]; }
V cross(V u, V v) {
  return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
          u[0] * v[1] - u[1] * v[0]};
}
V scale(I a, V v) { return {a * v[0], a * v[1], a * v[2]}; }
V add(V v, V w) { return {v[0] + w[0], v[1] + w[1], v[2] + w[2]}; }
inline Ans evaluate(const array<Wave, 4> &w) {
  int nx = 0, no = 0;
  V p = w[0].p, q = w[1].p, r = w[2].p;
  V cof[3] = {cross(q, r), cross(r, p), cross(p, q)};
  I d = dot(p, cof[0]);
  assert(d != 0);
  I val[4][6] = {};
  int n[4] = {};
  for (int i = 0; i < 4; i++) {
    auto t = w[i];
    n[i] = t.k == O ? 6 : 3;
    nx += t.k == X;
    no += t.k == O;
    for (int j = 0; j < 3; j++) {
      if (t.k == X)
        val[i][j] = dot(t.r, w[j].p);
      if (t.k == A)
        val[i][j] = t.r[j];
      if (t.k == O)
        for (int s = 0; s < 2; s++)
          val[i][2 * j + s] = dot(t.r, cof[j]) * t.u[s];
    }
  }
  Ans out = {};
  for (int i = 0; i < n[0]; i++)
    if (val[0][i])
      for (int j = 0; j < n[1]; j++)
        if (val[1][j])
          for (int k = 0; k < n[2]; k++)
            if (val[2][k])
              for (int l = 0; l < n[3]; l++)
                if (val[3][l]) {
                  I y = val[0][i] * val[1][j] * val[2][k] * val[3][l];
                  auto &z = tensor[nx][no][i][j][k][l];
                  for (int a = 0; a < 4; a++)
                    out[a] += z[a] * y;
                }
  for (auto &f : out) {
    if (no == 0)
      f *= d;
    if (no == 4) {
      assert(f % d == 0);
      f /= d;
    }
  }
  return out;
}
static long terms = 0, checked = 0;
static long long support[4] = {};
void check(const array<Wave, 5> &w) {
  Ans answer = {};
  for (int i = 0; i < 5; i++)
    for (int j = i + 1; j < 5; j++) {
      auto t = w[i], s = w[j];
      int inv = 0;
      for (int k = 0; k < i; k++)
        inv += (t.k != O || w[k].k != O);
      for (int k = 0; k < j; k++)
        if (k != i)
          inv += (s.k != O || w[k].k != O);
      V p = t.p, q = s.p, v = t.r, b = s.r;
      auto place = [&](int k, V r, U u = U{}) {
        if (r == V{} || (k == O && u == U{}))
          return;
        array<Wave, 4> y;
        int l = 0;
        for (int h = 0; h < 5; h++)
          if (h != i && h != j && w[h].k < k)
            y[l++] = w[h];
        int sign = (l + inv) % 2 ? -1 : 1;
        y[l++] = {k, add(p, q), r, u};
        for (int h = 0; h < 5; h++)
          if (h != i && h != j && w[h].k >= k)
            y[l++] = w[h];
        assert(l == 4);
        Ans z = evaluate(y);
        terms++;
        for (int a = 0; a < 4; a++) {
          answer[a] += z[a] * sign;
          if (z[a])
            support[a]++;
        }
      };
      if (t.k == X) {
        if (s.k == X)
          place(X, add(scale(2 * dot(q, v), b), scale(-2 * dot(p, b), v)));
        if (s.k == A)
          place(A, scale(2 * dot(q, v), b));
        if (s.k == O)
          place(
              O,
              add(scale(2 * dot(q, v) - dot(p, v), b), scale(2 * dot(v, b), p)),
              s.u);
      } else if (t.k == A) {
        auto [e, h, f] = v;
        if (s.k == A) {
          auto [E, H, F] = b;
          place(A, {4 * (h * E - e * H), 2 * (e * F - f * E),
                    4 * (f * H - h * F)});
        } else {
          auto [u, z] = s.u;
          place(O, b, {2 * (h * u + e * z), 2 * (f * u - h * z)});
        }
      } else {
        V z = cross(v, b);
        auto [u1, u2] = t.u;
        auto [w1, w2] = s.u;
        place(X, scale(-2 * (u1 * w2 - u2 * w1), z));
        place(A, scale(dot(q, z) - dot(p, z),
                       {2 * u1 * w1, -u1 * w2 - u2 * w1, -2 * u2 * w2}));
      }
    }
  checked++;
  assert(answer == Ans{});
}
void expand(array<Wave, 5> &w, int i, int weight) {
  if (i == 5) {
    if (!weight)
      check(w);
    return;
  }
  for (int j = 0; j < 3; j++) {
    w[i].r = {};
    w[i].r[j] = 1;
    if (w[i].k == O) {
      w[i].u = {1, 0};
      expand(w, i + 1, weight + 1);
      w[i].u = {0, 1};
      expand(w, i + 1, weight - 1);
    } else
      expand(w, i + 1, weight + (w[i].k == A ? 2 - 2 * j : 0));
  }
}
int main() {
  int x, a, o, i, j, k, l, count = 0;
  while (cin >> x >> a >> o >> i >> j >> k >> l) {
    assert(x + a + o == 4 && x >= 0 && a >= 0 && o >= 0);
    for (int u : {i, j, k, l})
      assert(u >= 0 && u < 6);
    for (auto &v : tensor[x][o][i][j][k][l]) {
      cin >> v;
      assert(cin && abs(v) <= 384);
    }
    count++;
  }
  assert(count == 1021);
  for (o = 0; o <= 4; o += 2)
    for (x = 0; x <= 5 - o; x++) {
      a = 5 - o - x;
      array<Wave, 5> w = {};
      for (i = 0; i < 5; i++)
        w[i].k = (i < x ? X : i < x + a ? A : O);
      for (i = 0; i < 3; i++)
        w[i].p[i] = 1;
      const int D = 3 + x + o / 2;
      for (i = 0; i <= D; i++)
        for (j = 0; i + j <= D; j++)
          for (k = 0; i + j + k <= D; k++) {
            w[3].p = {1 + 3 * i, 2 + 3 * j, 3 + 3 * k};
            w[4].p = scale(-1, add({1, 1, 1}, w[3].p));
            expand(w, 0, 0);
          }
    }
  cout << "grid-component checks " << checked << ", pair substitutions "
       << terms << ", nonzero outputs before alternating ";
  for (auto v : support)
    cout << " " << v;
  cout << endl;
  assert(checked == 357984 && terms == 3294315);
  assert(support[0] == 896828 && support[1] == 1828019);
  assert(support[2] == 1384234 && support[3] == 1188054);
}
