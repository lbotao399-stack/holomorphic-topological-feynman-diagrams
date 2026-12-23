// Alternated seven-wave vector test.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
constexpr int P = 251;
int md(int v) {
  v %= P;
  return v < 0 ? v + P : v;
}
int inv(int a) {
  for (int b = 1; b < P; b++)
    if (md(a * b) == 1)
      return b;
  abort();
}
using Vec = array<int, 5>;
int dot(Vec x, Vec y) {
  return md(inner_product(x.begin(), x.end(), y.begin(), 0));
}
Vec add(Vec a, Vec b, int u = 1, int v = 1) {
  for (int i = 0; i < 5; i++)
    a[i] = md(u * a[i] + v * b[i]);
  return a;
}
mt19937 gen(324089);
template <int n> struct Input {
  array<Vec, n> p{}, x{};
  void randomize() {
    p[n - 1] = {};
    for (int i = 0; i < n - 1; i++) {
      for (auto &a : p[i])
        a = gen() % P;
      p[n - 1] = add(p[n - 1], p[i], 1, -1);
    }
    for (int i = 0; i < n; i++) {
      for (auto &a : x[i])
        a = gen() % P;
      for (int j = 0; j < 5; j++)
        if (p[i][j]) {
          x[i][j] = md(x[i][j] - inv(p[i][j]) * dot(p[i], x[i]));
          break;
        }
      if (dot(p[i], x[i]))
        abort();
    }
  }
  Input<n - 1> merge(int i, int j) {
    Input<n - 1> z;
    z.p[0] = add(p[i], p[j]);
    z.x[0] = add(x[i], x[j], dot(p[i], x[j]), -dot(p[j], x[i]));
    if (dot(z.p[0], z.x[0]))
      abort();
    for (int s = 0, t = 1; s < n; s++)
      if (s != i && s != j)
        z.p[t] = p[s], z.x[t++] = x[s];
    return z;
  }
  int det(int mask) {
    Vec b[5];
    int c = 0;
    for (int i = 0; i < n; i++)
      if ((mask >> i) & 1)
        b[c++] = p[i];
    if (c != 5)
      abort();
    int t = 1;
    for (int j = 0; j < 5; j++) {
      int i = j;
      while (i < 5 && !b[i][j])
        i++;
      if (i == 5)
        return 0;
      if (i != j)
        swap(b[i], b[j]), t = -t;
      t = md(t * b[j][j]);
      for (i = j + 1; i < 5; i++)
        b[i] = add(b[i], b[j], 1, -md(b[i][j] * inv(b[j][j])));
    }
    return t;
  }
};
using Row = vector<int>;
struct Echelon {
  int m, rank = 0;
  vector<Row> piv;
  Echelon(int n) : m(n), piv(n) {}
  void add(Row a) {
    for (int j = 0; j < m; j++)
      if (a[j]) {
        if (piv[j].empty()) {
          int t = inv(a[j]);
          for (int i = j; i < m; i++)
            a[i] = md(a[i] * t);
          piv[j] = a;
          rank++;
          return;
        }
        int t = a[j];
        for (int i = j; i < m; i++)
          a[i] = md(a[i] - t * piv[j][i]);
      }
  }
};
template <int n> struct Symbol {
  array<int, n> f{};
  int a = 31, b = 0;
  void randomize() {
    while (true) {
      int k = gen() % (n - 4);
      b = (1 << (5 - k)) - 1 + (1 << (5 + k)) - (1 << 5);
      array<int, n> d{};
      for (int i = 0; i < n; i++)
        d[i] = ((a >> i) & 1) + ((b >> i) & 1);
      for (int i = 0; i < n; i++) {
        f[i] = gen() % (n - 1);
        if (f[i] >= i)
          f[i]++;
        d[f[i]]++;
      }
      if (*min_element(d.begin(), d.end()) >= 2)
        return;
    }
  }
};
template <int n> struct Move {
  int a, b, sgn;
  array<int, n> f;
};
template <int n> struct Panel {
  vector<Symbol<n>> syms;
  vector<vector<Move<n>>> moves;
  void build(int r) {
    for (int h = 0; h < r; h++) {
      Symbol<n> s;
      s.randomize();
      syms.push_back(s);
      moves.emplace_back();
      array<int, n> a;
      iota(a.begin(), a.end(), 0);
      do {
        Move<n> v{};
        v.sgn = 1;
        for (int i = 0; i < n; i++) {
          for (int j = 0; j < i; j++)
            if (a[j] > a[i])
              v.sgn = -v.sgn;
          if ((s.a >> i) & 1) {
            v.a |= 1 << a[i];
            for (int j = 0; j < i; j++)
              if (((s.a >> j) & 1) && a[j] > a[i])
                v.sgn = -v.sgn;
          }
          if ((s.b >> i) & 1) {
            v.b |= 1 << a[i];
            for (int j = 0; j < i; j++)
              if (((s.b >> j) & 1) && a[j] > a[i])
                v.sgn = -v.sgn;
          }
          v.f[i] = a[i] * n + a[s.f[i]];
        }
        moves.back().push_back(v);
      } while (next_permutation(a.begin(), a.end()));
    }
  }
  void eval(Input<n> &x, Row &row, int factor = 1) {
    int h[n * n], d[1 << n]{};
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        h[i * n + j] = dot(x.x[i], x.p[j]);
    for (int mask = 0; mask < (1 << n); mask++)
      if (__builtin_popcount(mask) == 5)
        d[mask] = x.det(mask);
    for (int j = 0; j < int(moves.size()); j++) {
      int64_t sum = 0;
      for (auto const &v : moves[j]) {
        int64_t t = md(v.sgn * d[v.a] * d[v.b]);
        for (int i = 0; i < n; i++) {
          t *= h[v.f[i]];
          if (i == 2)
            t %= P;
        }
        sum += t;
      }
      row[j] = md(row[j] + factor * (sum % P));
    }
  }
  void test(int k, int it) {
    Echelon e(moves.size());
    for (int j = 0; j < k; j++) {
      Input<n> x;
      x.randomize();
      Row r(moves.size());
      eval(x, r);
      e.add(r);
    }
    Panel<n> compact;
    for (int i = 0; i < int(moves.size()); i++)
      if (!e.piv[i].empty()) {
        compact.syms.push_back(syms[i]);
        compact.moves.push_back(std::move(moves[i]));
      }
    Echelon ee(e.rank);
    for (int j = 0; j < it; j++) {
      Input<n + 1> x;
      x.randomize();
      Row row(e.rank);
      for (int a = 0; a < n + 1; a++)
        for (int b = a + 1; b < n + 1; b++) {
          auto y = x.merge(a, b);
          compact.eval(y, row, (a + b) % 2 ? 1 : -1);
        }
      ee.add(row);
    }
    if (n == 6 ? (e.rank != 3 || ee.rank != 3)
               : (e.rank != 55 || ee.rank != 52))
      abort();
    cout << n << " " << k << " " << e.rank << " " << it << " " << ee.rank
         << endl;
  }
};
int main() {
#ifdef NDEBUG
#error Enable assertions
#endif
  Panel<6> x;
  x.build(60);
  x.test(12, 12);
  Panel<7> y;
  y.build(126);
  y.test(63, 66);
}
