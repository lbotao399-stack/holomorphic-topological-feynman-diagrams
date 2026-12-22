// Constant and linear insertions and a bracket test on the determinant divisor.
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
int sy(int a, int b) {
  if (a > b)
    swap(a, b);
  return a + b * (b + 1) / 2;
}
void symmetric() {
  constexpr int m = 70 * 24 * 5;
  Sparse e(m + 160 * 15, m + 160 * 15), h(350 + 300, 650);
  auto id = [](int i, int x, int c) { return i * 24 * 5 + x * 5 + c; };
  for (int i = 0; i < 70; i++)
    for (int l = 0; l < 24; l++)
      for (int c = 0; c < 5; c++) {
        Row r;
        for (auto [z, w] : QL[i][l])
          r.emplace_back(5 * z + c, w);
        for (auto [z, w] : Qe[i][c])
          r.emplace_back(350 + sy(z, l), -2 * w);
        int old = h.rank;
        h.add(r);
        if (h.rank != old)
          e.add({{id(i, l, c), 1}});
      }
  assert(h.rank == 650);
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int c = 0; c < 5; c++)
        for (int d = c; d < 5; d++) {
          Row r;
          for (auto [z, w] : QQ[i][j])
            r.emplace_back(m + 15 * z + sy(c, d), w);
          auto term = [&](int i, int j, int s) {
            for (auto [z, w] : Qe[i][c])
              r.emplace_back(id(j, z, d), s * w);
            for (auto [z, w] : Qe[i][d])
              r.emplace_back(id(j, z, c), s * w);
          };
          term(i, j, 1);
          term(j, i, -1);
          e.add(r);
        }
  assert(e.rank == e.n);
  cout << "constant-linear input " << h.rank << " joint " << e.rank << endl;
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
        if (d == 2 && d + (e == 4) + (qbs[i][0] == 4) - (qbs[i][1] == 4) -
                              (qbs[i][2] == 4) <
                          2)
          g.add({{pos(f, i, e), 1}});
        for (auto [h, z] : Qe[i][e])
          r.emplace_back(20 + f * 24 + h, z);
        int old = in.rank;
        in.add(r);
        if (in.rank > old)
          g.add({{pos(f, i, e), 1}});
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
  assert(in.rank == 116 && j.rank == 280 && g.rank == a2);
  cout << "constant d " << d << " in " << in.rank << " jacobi " << j.rank
       << " joint " << g.rank << endl;
}

// A single vector insertion at active momentum order at least one.
void single(int d) {
  Sparse rank(920, 920), in(4, 4);
  for (int f = 0; f < 4; f++)
    for (int i = 0; i < 70; i++) {
      int k = f * 70 + i;
      auto q = qbs[i];
      int m = d + (q[0] == 4) - (q[1] == 4) - (q[2] == 4);
      if (m < 1)
        rank.add({{k, 1}});
      if (d < 2)
        continue;
      Row r;
      for (auto term : Q.terms[i]) {
        auto x = term.first;
        int w = term.second;
        if (x.out == 4 && x.p[4] == 2)
          r.emplace_back(f, w * d * (d - 1));
        if (x.out < 4 && x.p[4] && x.p[f])
          r.emplace_back(x.out, -w * d);
      }
      int old = in.rank;
      in.add(r);
      if (in.rank > old)
        rank.add({{k, 1}});
    }
  for (int f = 0; f < 4; f++)
    for (int i = 0; i < 70; i++)
      for (int j = i + 1; j < 70; j++) {
        Row r;
        row<1>({f, i, j}, d, r);
        rank.add(r);
      }
  assert(in.rank == 4 * (d >= 2) && rank.rank == 920);
  cout << "single d " << d << " incoming " << in.rank << " joint " << rank.rank
       << endl;
}
int main() {
  init();
  setup();
  cout << "prime " << P << endl;
  symmetric();
  for (int d = 2; d <= 8; d++)
    test(d);
  for (int d = 0; d <= 10; d++)
    single(d);
}
