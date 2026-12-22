// Ordered constants with a cubic cutoff and the two-linear compatibility.
#include "../eight-transport/brackets.hpp"
Row Qe[70][5], QL[70][24];
void setup() {
  auto get = [&](Basis &B, int i, int j, Row &r) {
    for (auto [x, z] : B.terms[i])
      if (x.p[j]) {
        int v = -x.p[j] * z;
        x.p[j]--;
        int c = 0;
        while (!x.p[c])
          c++;
        int u = 5 * x.out + c;
        if (u < 24)
          r.emplace_back(u, v);
      }
    compact(r);
  };
  auto lin = [&](Basis &B, int i, int k, Row &r) {
    auto mono = [&](int a, int b, int w) {
      for (auto [x, z] : B.terms[i]) {
        if (x.out == b) {
          auto y = x;
          y.out = a;
          int v = B.ids[y.id()];
          if (v >= 0)
            r.emplace_back(v, w * z);
        }
        if (x.p[a]) {
          int s = x.p[a]--;
          x.p[b]++;
          int v = B.ids[x.id()];
          if (v >= 0)
            r.emplace_back(v, -w * s * z);
        }
      }
    };
    mono(k / 5, k % 5, 1);
    if (k / 5 == k % 5)
      mono(4, 4, -1);
    compact(r);
  };
  for (int i = 0; i < 70; i++) {
    for (int j = 0; j < 5; j++)
      get(Q, i, j, Qe[i][j]);
    for (int j = 0; j < 24; j++)
      lin(Q, i, j, QL[i][j]);
  }
}
constexpr int a0 = 4 * 70 * 5;
constexpr int a1 = a0 + 4 * 70 * 24;
constexpr int a2 = a1 + 4 * 160 * 5;
int pos(int f, int q, int c) { return q < 0 ? f * 5 + c : f * 350 + q * 5 + c; }
template <class F> void unit5(int q, int c, int i, int z, int d, F emit) {
  if (i == 4)
    emit(q, c, 2 * z * d);
  if (i == c)
    emit(q, 4, 2 * z);
  if (q >= 0)
    for (auto [h, w] : act[i][q])
      emit(h, c, z * w);
}
void active(int f, int x, int q, int e, int d, int sg, Row &r) {
  auto mono = [&](int a, int b, int c, int z) {
    if (a == 4) {
      auto emit = [&](int q, int e, int w) { r.emplace_back(pos(f, q, e), w); };
      unit5(q, e, c, z, d,
            [&](int y, int h, int t) { unit5(y, h, b, t, d, emit); });
      if (a == b)
        unit5(q, e, c, -2 * z, d, emit);
    } else {
      auto emit = [&](int q, int e, int w) { r.emplace_back(pos(a, q, e), w); };
      if (f == b)
        unit5(q, e, c, -2 * z, d, emit);
      if (f == c)
        unit5(q, e, b, -2 * z, d, emit);
    }
  };
  auto [a, b, c] = qbs[x];
  mono(a, b, c, 2 * sg);
  if (a == b)
    mono(c, c, c, -sg);
  if (a == c)
    mono(b, b, b, -sg);
}
void test(int d) {
  Sparse g(a2, 256), in(116, 116), j(280, 280);
  Row r;
  for (int f = 0; f < 4; f++)
    for (int i = 0; i < 70; i++)
      for (int e = 0; e < 5; e++) {
        r.clear();
        active(f, i, -1, e, d, 1, r);
        for (auto [h, z] : Qe[i][e])
          r.emplace_back(20 + f * 24 + h, z);
        auto &v = Q.v[i];
        int m = d + (e == 4) + (v.out == 4) - v.p[4];
        if (m < 3)
          g.add({{pos(f, i, e), 1}});
        else {
          int old = in.rank;
          in.add(r);
          if (in.rank > old)
            g.add({{pos(f, i, e), 1}});
        }
      }
  for (int f = 0; f < 4; f++)
    for (int i = 0; i < 70; i++)
      for (int l = 0; l < 24; l++) {
        r.clear();
        for (auto [k, w] : QL[i][l])
          r.emplace_back(70 * f + k, w);
        int old = j.rank;
        j.add(r);
        if (j.rank > old)
          g.add({{a0 + (70 * f + i) * 24 + l, 1}});
      }
  auto make = [&](int f, int i, int j, int e) {
    r.clear();
    active(f, i, j, e, d, 1, r);
    active(f, j, i, e, d, -1, r);
    for (auto [h, z] : Qe[i][e])
      r.emplace_back(a0 + (70 * f + j) * 24 + h, z);
    for (auto [h, z] : Qe[j][e])
      r.emplace_back(a0 + (70 * f + i) * 24 + h, -z);
    for (auto [h, z] : QQ[i][j])
      r.emplace_back(a1 + (160 * f + h) * 5 + e, z);
  };
  for (int f = 0; f < 4; f++)
    for (int i = 0; i < 70; i++)
      for (int l = i + 1; l < 70; l++)
        for (int e = 0; e < 5; e++) {
          make(f, i, l, e);
          g.add(r);
        }
  assert(g.rank == a2 && j.rank == 280 &&
         in.rank == (d == 1   ? 0
                     : d == 2 ? 16
                     : d == 3 ? 84
                              : 116));
  cout << "constant d " << d << " in " << in.rank << " jacobi " << j.rank
       << " joint " << g.rank << endl;
}
int qp(int i, int j) { return min(i, j) + max(i, j) * (max(i, j) + 1) / 2; }
void symmetry() {
  Sparse g(2485, 2485);
  Row r;
  auto term = [&](int i, int a, int j, int b, int s) {
    for (auto [u, t] : QL[i][a])
      for (auto [v, w] : QL[j][b])
        r.emplace_back(qp(u, v), s * t * w);
  };
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      if (QQ[i][j].empty()) {
        for (int a = 0; a < 24; a++)
          for (int b = a + 1; b < 24; b++) {
            r.clear();
            term(i, a, j, b, 1);
            term(i, b, j, a, -1);
            g.add(r);
            if (g.rank == g.n)
              break;
          }
      }
  assert(g.rank == 2485);
  cout << "symmetry " << g.rank << " missing " << g.n - g.rank << endl;
}
#ifndef EXTENDED_CONSTANTS
int main() {
  init();
  setup();
  symmetry();
  for (int d = 2; d <= 13; d++)
    test(d);
}
#endif
