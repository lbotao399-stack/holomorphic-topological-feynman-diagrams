// Translation-invariant ten-dimensional local symbols, determinant order two.
// A panel has h alternating X waves, r alternating b waves, and s further
// waves. In the current ideal these are symmetric P waves. In the fixed
// gauge quotients they have the slot symmetries specified in comparison.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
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
mt19937 gen(12516);
struct Wave {
  Vec p{}, v{};
  Wave br(const Wave &y) const {
    return {add(p, y.p), add(y.v, v, dot(y.p, v), -dot(p, y.v))};
  }
  Wave act(const Wave &y) const {
    return {add(p, y.p), add(y.v, y.p, dot(y.p, v), -dot(y.v, v))};
  }
  Wave g(const Wave &y) const {
    return {add(p, y.p), add({}, y.p, 0, md(dot(p, y.v) * dot(y.p, v)))};
  }
};
using Waves = vector<Wave>;
Waves sample(int h, int r, int s) {
  int n = h + r + s;
  Waves w(n);
  for (int i = 0; i < n - 1; i++) {
    for (int &a : w[i].p)
      a = gen() % P;
    w.back().p = add(w.back().p, w[i].p, 1, -1);
  }
  for (int i = 0; i < n; i++) {
    for (int &a : w[i].v)
      a = gen() % P;
    if (i < h) {
      for (int j = 0; j < 5; j++)
        if (w[i].p[j]) {
          w[i].v[j] = md(w[i].v[j] - dot(w[i].v, w[i].p) * inv(w[i].p[j]));
          break;
        }
      assert(!dot(w[i].v, w[i].p));
    }
  }
  return w;
}
int det(Vec *p, int m) {
  Vec a[5];
  int t = 1;
  for (int i = 0; i < 5; i++) {
    int k = __builtin_ctz(m);
    a[i] = p[k];
    m -= 1 << k;
  }
  for (int j = 0; j < 5; j++) {
    int i = j;
    while (i < 5 && !a[i][j])
      i++;
    if (i == 5)
      return 0;
    if (i != j)
      swap(a[i], a[j]), t = -t;
    t = md(t * a[j][j]);
    for (i = j + 1; i < 5; i++)
      a[i] = add(a[i], a[j], 1, -md(a[i][j] * inv(a[j][j])));
  }
  return t;
}
struct Move {
  int a, b, t, f[5];
};
using Group = array<int, 3>;
enum class Kind { ideal, quotient, cubic, trace };
struct Panel {
  Kind k;
  int forms;
  int h, r, s, n, m, start = 0;
  vector<vector<Move>> moves;
  Panel(Kind kind, int x, int b, int p)
      : k(kind), forms(b + (kind == Kind::ideal ? p : 0)), h(x), r(b), s(p),
        n(h + r + s), m(n + forms) {
    assert(m <= 12 && h <= 5 && m <= 10 + h);
  }
  void generate() {
    // Each momentum and each form polarization occurs in l once.
    // A repeated momentum gets label m+i so the Bianchi swaps leave it alone.
    int l[15], a[15];
    for (;;) {
      iota(l, l + m, 0);
      for (int i = m; i < 10 + h; i++)
        l[i] = m + gen() % n;
      if (k == Kind::quotient && m < 10 + h)
        l[m] = m + n - 1;
      for (int i = 9 + h; i > 0; i--)
        swap(l[i], l[gen() % (i + 1)]);
      bool ok = true;
      for (int i = 0; i < 10; i++)
        for (int j = i / 5 * 5; j < i; j++)
          if (l[i] % m == l[j] % m)
            ok = false;
      for (int i = 0; i < h; i++)
        if (l[10 + i] % m == i)
          ok = false;
      if (ok)
        break;
    }
    moves.emplace_back();
    iota(a, a + n, 0);
    do {
      do {
        do {
          int sg = 1;
          for (int i = 0; i < h + r; i++)
            for (int j = 0; j < i; j++)
              if (a[i] < a[j])
                sg = -sg;
          if (k == Kind::trace) {
            if ((a[n - 4] - h - r) / 2 != (a[n - 3] - h - r) / 2)
              continue;
            if (a[n - 4] > a[n - 3])
              sg = -sg;
            if (a[n - 2] > a[n - 1])
              sg = -sg;
          }
          if (k == Kind::quotient && a[n - 2] > a[n - 1])
            sg = -sg;
          // Project each form to momentum wedge polarization.
          for (int z = 0; z < (1 << forms); z++) {
            int u[15];
            int t = __builtin_popcount(z) % 2 ? -sg : sg;
            for (int i = 0; i < 10 + h; i++) {
              int v = l[i];
              if (v < h)
                u[i] = a[v];
              else if (v >= m)
                u[i] = a[v - m];
              else if (h + forms <= v && v < n)
                u[i] = a[v];
              else {
                int j = v >= n ? v - n : v - h;
                u[i] = ((z >> j) & 1) ^ (v >= n) ? a[h + j] + r + s : a[h + j];
              }
            }
            Move b{};
            for (int i = 0; i < 10; i++) {
              for (int j = i / 5 * 5; j < i; j++)
                if (u[i] < u[j])
                  t = -t;
              (i < 5 ? b.a : b.b) |= 1 << u[i];
            }
            if (__builtin_popcount(b.a) != 5 || __builtin_popcount(b.b) != 5)
              continue;
            b.t = t;
            for (int i = 0; i < h; i++)
              b.f[i] = m * a[i] + u[10 + i];
            moves.back().push_back(b);
          }
        } while (next_permutation(a + h + r, a + n));
      } while (next_permutation(a + h, a + h + r));
    } while (next_permutation(a, a + h));
  }
  void eval(const Waves &w, Row &row, int factor = 1) {
    assert(int(w.size()) == n);
    int d[4096], b[72];
    Vec v[12];
    for (int i = 0; i < n; i++)
      v[i] = w[i].p;
    for (int i = h; i < h + forms; i++)
      v[i + r + s] = w[i].v;
    for (int i = 0; i < h; i++)
      for (int j = 0; j < m; j++)
        b[i * m + j] = dot(w[i].v, v[j]);
    fill(d, d + (1 << m), -1);
    for (int i = 0; i < int(moves.size()); i++) {
      int64_t tot = 0;
      for (auto const &z : moves[i]) {
        if (d[z.a] < 0)
          d[z.a] = det(v, z.a);
        if (d[z.b] < 0)
          d[z.b] = det(v, z.b);
        int64_t x = md(z.t * d[z.a] * d[z.b]);
        for (int j = 0; j < h; j++)
          x *= b[z.f[j]];
        tot += x;
      }
      row[start + i] = md(row[start + i] + factor * (tot % P));
    }
  }
  // At fixed total momentum replace the relative momentum by three times
  // itself.
  static Waves stretch(Waves w) {
    int j = w.size() - 2;
    Vec x = w[j].p, y = w[j + 1].p;
    w[j].p = add(x, y, 2, -1);
    w[j + 1].p = add(y, x, 2, -1);
    return w;
  }
  int build(int dim, int at) {
    int len = k == Kind::ideal      ? dim * 5 + 48
              : k == Kind::quotient ? dim * 8 + 100
                                    : dim * 7 + 64;
    for (int i = 0; i < len; i++)
      generate();
    Echelon a(len);
    for (int i = 0; i < dim + 5; i++) {
      Row v(len);
      auto w = sample(h, r, s);
      if (k == Kind::quotient) {
        eval(w, v, -3);
        eval(stretch(w), v);
      } else
        eval(w, v);
      a.add(v);
    }
    cout << "basis " << h << " " << r << " " << s << " " << a.rank << " / "
         << dim << "\n";
    assert(a.rank == dim);
    int j = 0;
    for (int i = 0; i < len; i++)
      if (!a.piv[i].empty()) {
        if (j != i) {
          moves[j] = std::move(moves[i]);
        }
        j++;
      }
    moves.resize(j);
    start = at;
    return dim;
  }
  void differential(const Waves &w, Row &row, const Group &target) {
    auto [x, b, p] = target;
    auto sign = [](int j) { return j % 2 ? -1 : 1; };
    if (x == h + 1 && b == r && p == s) {
      for (int i = 0; i < x; i++) {
        for (int j = i + 1; j < x; j++) {
          auto y = w;
          y.erase(y.begin() + j);
          y.erase(y.begin() + i);
          y.insert(y.begin(), w[i].br(w[j]));
          eval(y, row, sign(i + j));
        }
        int end = x + b + (k == Kind::ideal ? p : 0);
        for (int j = x; j < end; j++) {
          auto y = w;
          y[j] = w[i].act(w[j]);
          y.erase(y.begin() + i);
          eval(y, row, -sign(i));
        }
        for (int j = end; j < int(w.size()); j++) {
          auto y = w;
          y[j].p = add(w[i].p, w[j].p);
          y.erase(y.begin() + i);
          eval(y, row, -sign(i) * dot(w[i].v, w[j].p));
        }
      }
    }
    if (k == Kind::ideal && x == h && b + 1 == r && p == s + 1) {
      for (int j = h + b; j < int(w.size()); j++) {
        auto y = w;
        y.erase(y.begin() + j);
        y.insert(y.begin() + h, w[j]);
        eval(y, row, sign(h));
      }
    }
    if (x == h + 2 && b + 1 == r && p == s) {
      for (int i = 0; i < x; i++)
        for (int j = i + 1; j < x; j++) {
          auto y = w;
          y.erase(y.begin() + j);
          y.erase(y.begin() + i);
          y.insert(y.begin() + h, w[i].g(w[j]));
          eval(y, row, sign(i + j + h));
        }
    }
  }
};
using Dims = map<Group, int>;
int test(const Dims &a, const Dims &b, Kind k, int least) {
  vector<Panel> panels;
  int len = 0;
  for (auto [g, d] : a) {
    auto [x, r, p] = g;
    if (k == Kind::ideal ? p < least : p != least)
      continue;
    panels.emplace_back(k, x, r, p);
    len += panels.back().build(d, len);
  }
  Echelon e(len);
  for (auto [g, d] : b) {
    auto [x, r, p] = g;
    if (k == Kind::ideal ? p < least : p != least)
      continue;
    int top = 0;
    for (auto &v : panels)
      if ((v.s == p && v.h + 1 == x && v.r == r) ||
          (v.s + 1 == p && v.h == x && v.r == r + 1) ||
          (v.s == p && v.h + 2 == x && v.r == r + 1))
        top += int(v.moves.size());
    for (int i = 0; i < min(d, top) + 3; i++) {
      auto w = sample(x, r, p);
      Row v(len);
      for (auto &z : panels)
        z.differential(w, v, g);
      if (k == Kind::quotient) {
        auto y = Panel::stretch(w);
        for (auto &u : v)
          u = md(-3 * u);
        for (auto &z : panels)
          z.differential(y, v, g);
      }
      e.add(v);
    }
    cout << "block " << x << " " << r << " " << p << " rank " << e.rank << "\n";
  }
  cout << (k == Kind::ideal ? "current power at least " : "gauge count ")
       << least << " source " << len << " rank " << e.rank << endl;
  return e.rank;
}
void current_ideal() {
  Dims a = {{{3, 0, 2}, 3}, {{2, 1, 2}, 13}, {{1, 2, 2}, 10}, {{0, 3, 2}, 1}};
  Dims b = {{{4, 0, 2}, 75}, {{3, 1, 2}, 164}, {{2, 2, 2}, 65}, {{1, 3, 2}, 2},
            {{2, 0, 3}, 5},  {{1, 1, 3}, 6},   {{0, 2, 3}, 1}};
  Dims c = {{{5, 0, 2}, 777}, {{4, 1, 2}, 1030}, {{3, 2, 2}, 240},
            {{2, 3, 2}, 4},   {{3, 0, 3}, 56},   {{2, 1, 3}, 40},
            {{1, 2, 3}, 2},   {{1, 0, 4}, 1}};
  assert(test(b, c, Kind::ideal, 3) == 12);
  assert(test(a, b, Kind::ideal, 2) == 27);
  assert(test(b, c, Kind::ideal, 2) == 291);
}
void three_four() {
  Dims a = {{{0, 3, 3}, 1},
            {{1, 2, 3}, 5},
            {{2, 1, 3}, 7},
            {{3, 0, 3}, 3},
            {{1, 1, 4}, 1}};
  Dims b = {{{1, 3, 3}, 3}, {{2, 2, 3}, 47}, {{3, 1, 3}, 108}, {{4, 0, 3}, 59},
            {{0, 3, 4}, 1}, {{1, 2, 4}, 14}, {{2, 1, 4}, 41},  {{3, 0, 4}, 27}};
  Dims c = {{{2, 3, 3}, 11},  {{3, 2, 3}, 253}, {{4, 1, 3}, 870},
            {{5, 0, 3}, 666}, {{1, 3, 4}, 2},   {{2, 2, 4}, 91},
            {{3, 1, 4}, 411}, {{4, 0, 4}, 397}};
  assert(test(a, b, Kind::trace, 4) == 1);
  assert(test(b, c, Kind::trace, 4) == 82);
  assert(test(a, b, Kind::cubic, 3) == 16);
  assert(test(b, c, Kind::cubic, 3) == 201);
}
void two() {
  Dims a = {{{1, 3, 2}, 2}, {{2, 2, 2}, 11}, {{3, 1, 2}, 13}, {{4, 0, 2}, 4}};
  Dims b = {
      {{2, 3, 2}, 9}, {{3, 2, 2}, 108}, {{4, 1, 2}, 221}, {{5, 0, 2}, 109}};
  Dims c = {
      {{3, 3, 2}, 32}, {{4, 2, 2}, 546}, {{5, 1, 2}, 1680}, {{6, 0, 2}, 1205}};
  assert(test(a, b, Kind::quotient, 2) == 30);
  assert(test(b, c, Kind::quotient, 2) == 417);
}
int main() {
#ifdef NDEBUG
#error Enable assertions
#endif
  current_ideal();
  gen.seed(12516);
  three_four();
  gen.seed(12516);
  two();
}
