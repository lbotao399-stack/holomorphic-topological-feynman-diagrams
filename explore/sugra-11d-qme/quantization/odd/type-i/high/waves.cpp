// Integer wave evaluation of the two linked chain equations.
// Rank modulo 251 selects independent tests. The entries sent to standard
// output are unreduced integers. Compile with signed-overflow traps enabled.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
static constexpr int P = 251;
int md(int64_t v) {
  v %= P;
  return int(v < 0 ? v + P : v);
}
int inv(int a) {
  int s = 1;
  for (int i = P - 2; i; i >>= 1, a = md(a * a))
    if (i & 1)
      s = md(s * a);
  assert(a);
  return s;
}
using I = int64_t;
using Vec = array<I, 5>;
using Row = vector<I>;
I dot(const Vec &x, const Vec &y) {
  return inner_product(x.begin(), x.end(), y.begin(), I(0));
}
Vec lin(const Vec &x, const Vec &y, I s = 1, I t = 1) {
  Vec a;
  for (int i = 0; i < 5; i++)
    a[i] = s * x[i] + t * y[i];
  return a;
}
int sign(int i) { return 1 - 2 * (i & 1); }
struct Wave {
  Vec p{}, u{};
  Wave br(const Wave &y) const {
    return {lin(p, y.p), lin(y.u, u, dot(y.p, u), -dot(p, y.u))};
  }
  Wave act(const Wave &y) const {
    return {lin(p, y.p), lin(y.u, y.p, dot(y.p, u), -dot(y.u, u))};
  }
  Wave g(const Wave &y) const {
    return {lin(p, y.p), lin({}, y.p, 0, dot(p, y.u) * dot(y.p, u))};
  }
};
using Waves = vector<Wave>;
mt19937 gen(747694);
struct Rank {
  int n, rank = 0;
  vector<Row> refs;
  Rank(int n) : n(n), refs(n) {}
  bool add(Row a) {
    assert(int(a.size()) == n);
    for (auto &x : a)
      x = md(x);
    for (int i = 0; i < n; i++)
      if (a[i]) {
        if (refs[i].empty()) {
          int t = inv(int(a[i]));
          for (int j = i; j < n; j++)
            a[j] = md(t * a[j]);
          refs[i] = std::move(a);
          rank++;
          return true;
        }
        int f = int(a[i]);
        for (int j = i; j < n; j++)
          a[j] = md(a[j] - f * refs[i][j]);
      }
    return false;
  }
};
// Exact integer determinant by fraction-free row elimination.
I det(const Vec *x, int m) {
  Vec a[5];
  int sign = 1;
  for (int j = 0; j < 5; j++) {
    int i = __builtin_ctz(m);
    a[j] = x[i];
    m -= 1 << i;
  }
  I prev = 1;
  for (int j = 0; j < 4; j++) {
    int i = j;
    while (i < 5 && !a[i][j])
      i++;
    if (i == 5)
      return 0;
    if (i != j)
      swap(a[i], a[j]), sign = -sign;
    for (i = j + 1; i < 5; i++)
      for (int k = j + 1; k < 5; k++) {
        I u = a[j][j] * a[i][k] - a[i][j] * a[j][k];
        assert(u % prev == 0);
        a[i][k] = u / prev;
      }
    prev = a[j][j];
  }
  return sign * a[4][4];
}
struct Shape {
  // Modes 2 and 3 are unrestricted in the two gauge jets at the respective
  // orders. Mode 4 quotients by all currents at order three. Modes 5 and 6
  // quotient by the fully alternating currents at orders two and three.
  // Only mode 7 allows undifferentiated vector jets (order two).
  int h, r, mode;
  int n() const { return h + r + 2; }
  int m() const { return h + 2 * r + 2; }
  int weight() const { return mode == 2 || mode == 5 || mode == 7 ? 10 : 15; }
  int gauge() const { return h + r; }
  auto operator<=>(const Shape &) const = default;
  friend ostream &operator<<(ostream &o, const Shape &g) {
    return o << g.h << " " << g.r << " " << g.mode;
  }
};
Waves sample(const Shape &g) {
  Waves w(g.n());
  for (int i = 0; i < g.n(); i++) {
    if (i < g.n() - 1) {
      for (I &a : w[i].p)
        a = int(gen() % 3) - 1;
      w.back().p = lin(w.back().p, w[i].p, 1, -1);
    }
    if (i < g.gauge())
      for (I &a : w[i].u)
        a = int(gen() % 3) - 1;
    if (i < g.h) {
      auto &x = w[i];
      for (int j = 0; j < 5; j++)
        if (x.p[j]) {
          x.u[j] -= dot(x.p, x.u) * x.p[j];
          break;
        }
      assert(!dot(x.p, x.u));
    }
  }
  return w;
}
using Word = array<uint8_t, 24>;
struct Move {
  array<uint16_t, 3> masks;
  array<uint8_t, 8> pairs;
  auto operator<=>(const Move &) const = default;
};
struct Entry {
  Move u;
  int s;
};
struct Column {
  Word seed{};
  vector<Entry> terms;
};
struct Panel : Shape {
  vector<Column> cols;
  int off = 0;
  I *d;
  Vec v[16];
  I pairs[128];
  Panel(Shape g) : Shape(g) { assert(m() <= 16 && h <= 8); }
  bool make(Column &c, int prefer) {
    int l[24]{}, at = 0;
    // Tags 0..n-1 for momenta, n..m-1 for form polarizations, m+t for repeated
    // momenta.
    for (int i = (mode == 7 ? h : 0); i < m(); i++)
      l[at++] = i;
    if (mode != 7)
      for (int i = 0; i < h; i++)
        l[at++] = m() + i;
    if (at > weight() + h)
      return false;
    while (at < weight() + h)
      l[at++] = m() + gen() % n();
    for (int j = at - 1; j > 0; j--)
      swap(l[j], l[gen() % (j + 1)]);
    if (prefer)
      for (int i = h; i < h + r; i++) {
        int j = int(find(l, l + at, i) - l);
        if (j < weight()) {
          int k = int(find(l, l + at, i + n() - h) - l);
          for (int a = 0; a < 5; a++) {
            int t = j / 5 * 5 + (j + 1 + a) % 5;
            if (t != j && (l[t] < h || l[t] >= m())) {
              swap(l[k], l[t]);
              break;
            }
          }
        }
      }
    auto lab = [&](int x) { return x >= m() ? x - m() : x; };
    for (int i = 0; i < weight(); i++)
      for (int j = i / 5 * 5; j < i; j++)
        if (lab(l[i]) == lab(l[j]))
          return false;
    for (int i = 0; i < h; i++)
      if (lab(l[weight() + i]) == i)
        return false;
    for (int i = 0; i < at; i++)
      c.seed[i] = l[i];
    return expand(c);
  }
  bool expand(Column &c) {
    auto &l = c.seed;
    int a[16];
    iota(a, a + n(), 0);
    int ds[12]{}, nr = 0;
    for (int i = h; i < h + r; i++) {
      int j = int(find(l.begin(), l.begin() + weight() + h, i) - l.begin()),
          k = int(find(l.begin(), l.begin() + weight() + h, i + n() - h) -
                  l.begin());
      assert(j < weight() + h && k < weight() + h);
      if (j < weight() && j / 5 == k / 5)
        continue;
      ds[i - h] = 1 << nr++;
    }

    vector<pair<Move, int>> tmp;
    do {
      do {
        do {
          int s = 1;
          for (int i = 0; i < n(); i++)
            for (int j = 0; j < i; j++)
              if (a[j] > a[i])
                s = -s;
          for (int z = 0; z < (1 << nr); z++) {
            int u[24], sg = s * sign(__builtin_popcount(z));
            for (int i = 0; i < weight() + h; i++) {
              int e = l[i];
              if (e >= m())
                u[i] = a[e - m()];
              else if (e < h || (e >= gauge() && e < n()))
                u[i] = a[e];
              else {
                int v = e < n() ? e : e - n() + h;
                u[i] =
                    a[v] + (((e >= n()) ^ bool(z & ds[v - h])) ? (n() - h) : 0);
              }
            }
            Move t{};
            bool ok = true;
            for (int i = 0; i < weight(); i++) {
              auto &mask = t.masks[i / 5];
              if (mask & (1 << u[i])) {
                ok = false;
                break;
              }
              sg *= sign(__builtin_popcount(mask >> (1 + u[i])));
              mask |= 1 << u[i];
            }
            if (!ok)
              continue;
            sort(t.masks.begin(), t.masks.begin() + weight() / 5);
            for (int i = 0; i < h; i++)
              t.pairs[a[i]] = u[weight() + i];
            tmp.push_back({t, sg});
          }
        } while (next_permutation(a + h + r, a + n()));
      } while (next_permutation(a + h, a + h + r));
    } while (next_permutation(a, a + h));
    sort(tmp.begin(), tmp.end());
    for (size_t i = 0; i < tmp.size();) {
      int s = 0;
      size_t j = i;
      for (; j < tmp.size() && tmp[j].first == tmp[i].first; j++)
        s += tmp[j].second;
      if (s)
        c.terms.push_back({tmp[i].first, s});
      i = j;
    }
    return !c.terms.empty();
  }
  void eval(const Waves &w, Row &row, I s) {
    assert(int(w.size()) == n());
    for (int i = 0; i < n(); i++)
      v[i] = w[i].p;
    for (int i = h; i < h + r; i++)
      v[n() + i - h] = w[i].u;
    for (int j = 0; j < h; j++)
      for (int i = 0; i < m(); i++)
        pairs[j * 16 + i] = dot(w[j].u, v[i]);
    I dm[65536];
    d = dm;
    fill(d, d + (1 << m()), numeric_limits<I>::min());
    for (size_t j = 0; j < cols.size(); j++) {
      int64_t total = 0;
      for (auto const &term : cols[j].terms) {
        auto &t = term.u;
        I x = 1;
        for (int i = 0; i < h; i++)
          x *= pairs[i * 16 + t.pairs[i]];
        if (!x)
          continue;
        for (int k = 0; k < weight() / 5; k++) {
          int a = t.masks[k];
          I z = d[a];
          if (z == numeric_limits<I>::min())
            z = d[a] = det(v, a);
          x *= z;
        }
        total += x * term.s;
      }
      row[off + j] += s * total;
    }
  }
  void diff(const Waves &w, Row &row, const Shape &g, int sg) {
    if (weight() != g.weight())
      return;
    auto [x, b, c] = g;
    if (x == h + 1 && b == r) {
      for (int i = 0; i < x; i++) {
        for (int j = i + 1; j < x; j++) {
          auto y = w;
          y.erase(y.begin() + j);
          y.erase(y.begin() + i);
          y.insert(y.begin(), w[i].br(w[j]));
          eval(y, row, sg * sign(i + j));
        }
        for (int j = x; j < int(w.size()); j++) {
          auto y = w;
          I s = -sg * sign(i);
          if (j < x + b)
            y[j] = w[i].act(w[j]);
          else {
            s *= dot(w[i].u, w[j].p);
            y[j].p = lin(w[i].p, w[j].p);
          }
          y.erase(y.begin() + i);
          if (s)
            eval(y, row, s);
        }
      }
    }
    if (x == h + 2 && b + 1 == r) {
      for (int i = 0; i < x; i++)
        for (int j = i + 1; j < x; j++) {
          auto y = w;
          y.erase(y.begin() + j);
          y.erase(y.begin() + i);
          y.insert(y.begin() + h, w[i].g(w[j]));
          eval(y, row, 2 * sg * sign(i + j + h));
        }
    }
  }
  template <class F> static void project(Waves w, Shape g, F f) {
    // Exchange the first b with the tested current momentum and potential.
    if (g.mode == 5 || g.mode == 6) {
      f(w, 1);
      int k = g.gauge();
      auto u = w[g.h];
      w[g.h] = Wave{lin(w[k].p, w[k + 1].p), w[k + 1].p};
      w[k].p = lin(u.p, u.u, 1, -1);
      w[k + 1].p = u.u;
    }
    // At fixed total momentum, remove terms linear in the relative momentum.
    if (g.mode == 4) {
      f(w, -3);
      auto &a = w[g.gauge()].p, &b = w.back().p;
      Vec c = lin(a, b, 2, -1);
      b = lin(b, a, 2, -1);
      a = c;
    }
    f(w, 1);
  }
  int build(int dim, int shift, int extra = 35) {
    int len = 2 * dim + extra;
    int rank = 0;
    int it = 0;
    while (rank < dim) {
      assert(++it < 25);
      while (int(cols.size()) < len) {
        Column c;
        if (make(c, gen() % 4 != 0))
          cols.push_back(std::move(c));
      }
      Rank ec(len);
      for (int i = 0; i < dim + 18; i++) {
        Row v(len);
        project(sample(*this), *this, [&](auto &w, int sg) { eval(w, v, sg); });
        ec.add(v);
      }

      rank = ec.rank;
      assert(rank <= dim);
      vector<Column> keep;
      for (int i = 0; i < len; i++)
        if (!ec.refs[i].empty())
          keep.push_back(std::move(cols[i]));
      cols.swap(keep);
      len = dim + extra + 2 * (dim - rank);
    }
    off = shift;

    return dim;
  }
};
using Dims = map<Shape, int>;
I wedge(Vec a, Vec b, Vec c, Vec d, Vec e) {
  Vec vals[5] = {a, b, c, d, e};
  return det(vals, 31);
}
// The two exterior contractions with the polarized half-current G/2.
I chain(const Waves &w, int r) {
  assert(int(w.size()) == 3 + r);
  auto t = w[0].p, u = w[1].p;
  I scalar = dot(t, w[1].u) * dot(u, w[0].u);
  auto F = w.back();
  int pr[] = {2, 3, 4, 5, 6};
  I val = 0;
  do {
    int sg = 1;
    for (int i = 0; i < r; i++)
      for (int j = 0; j < i; j++)
        if (pr[i] < pr[j])
          sg = -sg;
    auto U = [&](Vec a) { return wedge(w[pr[0]].p, w[pr[0]].u, F.p, F.u, a); };
    auto V = [&](Vec a) {
      return wedge(w[pr[r - 1]].p, w[pr[r - 1]].u, t, u, a);
    };
    Wave mid = w[pr[r / 2]];
    if (r == 3) {
      I z = U(mid.p) * V(mid.u) - U(mid.u) * V(mid.p);
      val += sg * z;
    } else {
      auto a = w[pr[1]], b = w[pr[3]];
      auto L = lin(a.p, a.u, U(a.u), -U(a.p));
      auto R = lin(b.p, b.u, V(b.u), -V(b.p));
      auto k = lin(lin(t, u), lin(b.p, w[pr[4]].p));
      I z = wedge(L, mid.p, mid.u, k, R);
      val += sg * z;
    }
  } while (next_permutation(pr, pr + r));
  return scalar * val;
}
// The gauge transport generated by the mixed quintic, multiplied by six.
// Use the two X slots i,j and the form slot l for the inserted vector.
void correction(Panel &z, const Waves &w, Row &v, int sg) {
  for (int i = 0; i < 3; i++)
    for (int j = i + 1; j < 3; j++)
      for (int l = 3; l < 7; l++) {
        I scalar = dot(w[i].p, w[j].u) * dot(w[j].p, w[i].u);
        Waves y{w[3 - i - j]};
        for (int u = 3; u < 7; u++)
          if (u != l)
            y.push_back(w[u]);
        y.push_back(w[7]);
        y.push_back(w[8]);
        for (int k = 4; k < 6; k++) {
          auto u = y;
          I val = wedge(w[l].p, w[l].u, w[i].p, w[j].p, y[k].p);
          u[k].p = lin(lin(w[l].p, y[k].p), lin(w[i].p, w[j].p));
          z.eval(u, v, sg * sign(i + j - 1 + 6 - l) * scalar * val);
        }
      }
}
void check() {
  Dims a = {{{0, 6, 3}, 2}, {{1, 5, 3}, 23}, {{2, 4, 4}, 78}};
  Dims b = {{{1, 6, 6}, 1}, {{2, 5, 6}, 29}, {{3, 4, 4}, 93}, {{2, 3, 5}, 3}};
  vector<Panel> panels;
  int len = 0;
  for (auto [g, d] : a) {
    panels.emplace_back(g);
    len += panels.back().build(d, len);
  }
  Panel z({1, 3, 2});
  len += z.build(3, len);
  for (auto [g, dim] : b) {
    Panel ambient(g);
    ambient.build(dim, 0);
    Rank rows(dim);
    int count = 0;
    // Rows are selected on the full ambient target, before any source is
    // evaluated.
    while (rows.rank < dim) {
      assert(++count < dim + 100);
      auto w = sample(g);
      Row raw(dim);
      Panel::project(w, g,
                     [&](const Waves &u, int s) { ambient.eval(u, raw, s); });
      if (!rows.add(raw))
        continue;
      Row v(len + 2);
      Panel::project(w, g, [&](const Waves &u, int s) {
        for (auto &p : panels)
          p.diff(u, v, g, s * (g.h == 3 ? 6 : 1));
        z.diff(u, v, g, s);
        if (g.h == 2) {
          Waves y(u.begin(), u.end() - 1);
          int k = g.gauge();
          y.back() = Wave{lin(u[k].p, u[k + 1].p), u[k + 1].p};
          v[len + (g.r == 5)] += s * chain(y, g.r);
        }
        if (g.h == 3)
          correction(z, u, v, s);
      });
      for (auto a : v)
        cout << a << " ";
      cout << "\n";
    }
    cerr << "independent tests " << g << " " << rows.rank << " / " << dim
         << endl;
  }
  // Bare-vector ambiguity of the order-two generator.
  Panel bare({1, 3, 7});
  bare.build(10, 0);
  Rank im(10);
  Shape t{2, 3, 5};
  for (int i = 0; i < 36; i++) {
    Row v(10);
    Panel::project(sample(t), t,
                   [&](const Waves &w, int sg) { bare.diff(w, v, t, sg); });
    im.add(v);
  }
  cerr << "unrestricted rank " << im.rank << endl;
  assert(im.rank == 9);
}
int main() { check(); }
