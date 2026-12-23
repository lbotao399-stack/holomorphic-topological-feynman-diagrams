#include "rotation.hpp"
#include "insertion.hpp"
int variation_count = 0;
#include <random>
#include <sys/resource.h>
static_assert(P == 251);
int peak() {
  struct rusage v;
  getrusage(RUSAGE_SELF, &v);
#ifdef __APPLE__
  return v.ru_maxrss >> 20;
#else
  return v.ru_maxrss >> 10;
#endif
}
double elapsed() { return double(clock()) / CLOCKS_PER_SEC; }
struct Entry {
  unsigned i : 24;
  unsigned a : 8;
  Entry(int x, int y) : i(x), a(y) { ck(int(i) == x && int(a) == y && y >= 0 && y < P); }
};
using Pack = vector<Entry>;
using Packed = vector<Pack>;
struct Step {
  int i, j, scale;
  Pack lower, upper;
  Step(Pivot &v, Col &links, int row, int col) : i(row + v.i), j(col + v.j), scale(-1) {
    for (auto [k, c] : links)
      lower.emplace_back(k + col, c);
    for (auto [k, c] : v.col) {
      if (k == v.i)
        scale = md(-inv(c));
      else
        upper.emplace_back(k + row, c);
    }
    ck(scale >= 0);
  }
};
struct Cell {
  int radial, L, p, b, offset[3], size[3];
  int gp = 0, ranks[2] = {};
  vector<Step> steps[2];
  vector<int> free;
};
using Byte = uint8_t;
using Tiny = vector<Byte>;
using Wide = vector<uint32_t>;
struct Batch {
  int n, count = 0;
  Wide buf;
  bool active = false;
  Batch(int n) : n(n), buf(n) {}
  void add(int c, Tiny const &a) {
    if (!c || a.empty())
      return;
    if (!count)
      fill(buf.begin(), buf.end(), 0u);
    if (count == 32000) {
      for (auto &x : buf)
        x %= P;
      count = 1;
    }
    count++;
    for (int i = 0; i < n; ++i)
      buf[i] += c * a[i];
  }
  bool finish() {
    if (!count)
      return false;
    count = 0;
    uint32_t a = 0;
    for (auto &x : buf) {
      x %= P;
      a |= x;
    }
    return a;
  }
  void emit(Tiny &t, int m = 1) {
    if (!finish())
      return;
    ck(t.empty());
    t.resize(n);
    for (int i = 0; i < n; ++i)
      t[i] = buf[i] * m % P;
  }
};
struct Transfer {
  bool landing = false;
  Profile rf;
  array<Basis, 3> basis;
  V levels[3];
  vector<Cell> cells;
  vector<int> free;
  int side;
  int N[3] = {0, 0, 0}, rc[2] = {0, 0};
  Packed all[2], aux[2];
  array<V, 2> chosen;
  map<int, array<int, 3>> counts;
  int lowerD = 0, upperD = 20;
  bool partial = false;
  Transfer() = default;
  Transfer(Profile p, int side) : rf(p), side(side) {
    ck(p.basic && p.mode == 0);
    map<array<int, 5>, array<Basis, 3>> data;
    for (int power = 0; power <= variation_count; power++)
      for (int radial = 0; radial <= radial_height; radial++)
        for (int i = 0; i < 3; i++) {
          Profile z = rf;
          z.T += 2 * power;
          z.n += i - 1;
          z.h -= i - 1 + 4 * radial;
          auto b = make_unique<Builder>(z);
          for (auto &w : b->words)
            data[{power, -radial, signedlen(w, z.n), -max(1, int(w[0])), db(w)}][i].push_back(
                std::move(w));
        }
    for (auto &[deg, rows] : data) {
      auto [power, rad, L, p0, b] = deg;
      Cell c;
      c.radial = -rad + 10 * power;
      c.L = L + 100 * rad + 1000 * power;
      c.p = -p0;
      c.b = b;
      for (int i = 0; i < 3; i++) {
        c.offset[i] = N[i];
        c.size[i] = rows[i].size();
        N[i] += c.size[i];
        for (auto &w : rows[i]) {
          levels[i].push_back(cells.size());
          basis[i].push_back(std::move(w));
        }
      }
      cells.push_back(std::move(c));
    }
    for (int u = 0; u < 2; u++) {
      all[u].resize(N[2 * u]);
      chosen[u].resize(N[2 * u]);
    }
    ck(N[0] < 1 << 24 && N[1] < 1 << 24 && N[2] < 1 << 24);
    cout << "dims " << N[0] << " " << N[1] << " " << N[2] << endl;
  }
  bool want(int u) { return !side || (u == 0 ? side > 0 : side < 0); }
  Basis slice(int i, Cell const &c) {
    auto a = basis[i].begin() + c.offset[i];
    return Basis(a, a + c.size[i]);
  }
  void factor() { factorWith(matrix, INT64_MAX); }
  template <class Make> void factorWith(Make make, int64_t cap) {
    method = 1;
    dbmode = 1;
    for (auto &c : cells) {
      int n = c.size[1];
      if (!n)
        continue;
      auto l = slice(0, c), m = slice(1, c), t = slice(2, c);
      Mat a = make(l, m, rf), q = make(m, t, rf);
      product(a, q, c.size[2]);
      Mat b = transpose(q, c.size[2]);
      Mat().swap(q);
      V used(n);
      Sparse u(a, used), v(b, used);
      Solve pair[2];
      for (int i = 0; i < 2; i++)
        if (want(i))
          pair[i].links.resize(c.size[2 * i]);
      while (true) {
        auto x = u.choice(), y = v.choice();
        if (x == INT64_MAX && y == INT64_MAX)
          break;
        if (u.cost + v.cost + min(x, y) > cap) {
          partial = true;
          break;
        }
        if (x < y || (x == y && u.lc < v.lc)) {
          v.remove_row(u.pi);
          u.step(used, want(0) ? &pair[0] : nullptr);
        } else {
          u.remove_row(v.pi);
          v.step(used, want(1) ? &pair[1] : nullptr);
        }
      }
      for (int i = 0; i < 2; i++) {
        for (auto &h : pair[i].history) {
          int j = h.j + c.offset[2 * i];
          ck(!chosen[i][j]);
          chosen[i][j] = 1;
          c.steps[i].emplace_back(h, pair[i].links[h.j], c.offset[1], c.offset[2 * i]);
        }
        int rank = i ? v.rank : u.rank;
        if (want(i))
          ck(rank == int(c.steps[i].size()));
        c.ranks[i] = rank;
        rc[i] += rank;
        counts[c.L][1 + i] += rank;
      }
      for (int i = 0; i < n; i++)
        if (!used[i]) {
          free.push_back(c.offset[1] + i);
          c.free.push_back(c.offset[1] + i);
        }
      counts[c.L][0] += n;
      ck(u.rank + v.rank + int(c.free.size()) == n);
      if (n > 16000)
        cerr << "factor " << c.L << " " << c.p << " " << c.b << " " << n << " "
             << c.free.size() << " " << peak() << " " << elapsed() << endl;
      ck(peak() < 2400);
    }
    cout << "diagonal " << rc[0] << " " << rc[1] << " remain " << free.size() << endl;
  }

  void generate(int u, bool sameLength = false) {
    unordered_map<u16string_view, int> ids;
    unordered_map<Word, int, Hash> extra[2];
    ids.reserve(N[u + 1]);
    for (int i = 0; i < N[u + 1]; i++)
      ck(ids.emplace(basis[u + 1][i], i).second);
    Full d(rf);
    struct Node {
      const Word *word;
      bool y;
      int radial;
    };
    vector<Node> work;
    int64_t nz = 0;
    auto expand = [&](int origin, Word const &w, bool source, bool y, int radial) {
      if (sameLength) {
        // The exterior second-index sum equals L+M on a terminal or
        // auxiliary word. Impose zero budget at every node.
        d.r.hi -= d.budget(w);
        ck(!d.budget(w));
      }
      int dest = radial;
      Col col;
      auto add = [&](Word t, bool yy, int c) {
        if (!c)
          return;
        auto a = lower_bound(t.begin() + 1, t.end(), F), b = upper_bound(a, t.end(), F);
        int p = int(t[0]) - int(b - a);
        if (p < rf.pmin || d.budget(t) < 0)
          return;
        t.erase(a, b);
        t[0] = p;
        auto l = lower_bound(t.begin() + 1, t.end(), L);
        bool ell = l != t.end() && *l == L;
        if (p > 1 && (ell || (yy && binary_search(t.begin() + 1, t.end(), U)))) {
          auto [f, newentry] = extra[yy].emplace(t, int(work.size()));
          if (newentry) {
            work.push_back({&f->first, yy, dest});
            aux[u].emplace_back();
          }
          ck(work[f->second].radial == dest);
          col.emplace_back(-1 - f->second, c);
          return;
        }
        if (!yy) {
          if (p != 1 || !ell)
            return;
          t.erase(l);
          t[0] = 0;
        }
        if ((lowerD || upperD < 20) && (db(t) < lowerD || db(t) > upperD))
          return;
        if (landing) {
          int len = signedlen(t, rf.n + u);
          if (u ? len != rf.hi : len <= rf.lo)
            return;
        }
        auto f = ids.find(t);
        if (landing && !u && f == ids.end())
          return; // zero row in the active kernel
        if (f == ids.end()) {
          cerr << show(w) << " -> " << show(t) << " " << c << endl;
          ck(false);
        }
        int k = f->second;
        ck(cells[levels[u + 1][k]].radial == dest);
        if (sameLength)
          ck(cells[levels[u + 1][k]].L == d.r.hi);
        if (source)
          ck(levels[u][origin] <= levels[u + 1][k]);
        col.emplace_back(k, c);
      };
      if (source)
        d.direct(w, add);
      else
        d.expand(w, y, add);
      for (dest = radial - 1; dest >= radial / 10 * 10; dest--)
        rotation(w, source, y, radial - dest, add);
      if (variation_count && radial < 10)
        for (dest = radial + 10; dest >= 10; dest--)
          jrotation(w, source, y, radial + 10 - dest, add);
      combine(col);
      nz += col.size();
      if (!u) {
        auto &out = source ? all[u][origin] : aux[u][origin];
        out.reserve(col.size());
        for (auto [j, c] : col)
          out.emplace_back(j >= 0 ? j : N[1] - 1 - j, c);
      } else {
        int a = source ? origin : N[1] + origin;
        for (auto [j, c] : col) {
          // Terminal target labels and extra labels must be disjoint.
          if (j < 0)
            aux[u][-j - 1].emplace_back(a, c);
          else
            all[u][j].emplace_back(a, c);
        }
      }
    };
    for (int i = 0; i < N[u]; i++) {
      expand(i, basis[u][i], true, false, cells[levels[u][i]].radial);
      if (i % 100000 == 99999) {
        cerr << "direct " << u << " " << i << " " << nz << " " << work.size() << " " << peak()
             << " " << elapsed() << endl;
        ck(peak() < 2350);
      }
    }
    for (int i = 0; i < int(work.size()); i++) {
      auto item = work[i];
      expand(i, *item.word, false, item.y, item.radial);
      if (i % 100000 == 99999) {
        cerr << "nodes " << u << " " << i << " " << nz << " " << work.size() << " " << peak()
             << " " << elapsed() << endl;
        ck(peak() < 2350);
      }
    }
    ck(work.size() == aux[u].size());
    cerr << "maps " << u << " " << nz << " " << work.size() << " " << peak() << " "
         << elapsed() << endl;
  }
  V probe(int u, mt19937 &rng) const {
    V x(N[1] + aux[u].size()), a(aux[u].size());
    for (auto &col : all[u]) {
      int y = rng() % P;
      for (auto e : col)
        x[e.i] = md(x[e.i] + e.a * y);
    }
    for (auto &col : aux[u])
      for (auto e : col)
        if (int(e.i) >= N[1])
          a[e.i - N[1]]++;
    V work;
    for (int i = 0; i < int(a.size()); i++)
      if (!a[i])
        work.push_back(i);
    for (int i = 0; i < int(work.size()); i++) {
      int j = work[i];
      for (auto e : aux[u][j]) {
        x[e.i] = md(x[e.i] + e.a * x[N[1] + j]);
        if (int(e.i) >= N[1] && !--a[e.i - N[1]])
          work.push_back(e.i - N[1]);
      }
    }
    ck(work.size() == a.size());
    x.resize(N[1]);
    return x;
  }
  void probes() {
    mt19937 rng(393133);
    for (int it = 0; it < 5; it++) {
      auto a = probe(0, rng), b = probe(1, rng);
      int c = 0;
      for (int j = 0; j < N[1]; j++)
        c = md(c + a[j] * b[j]);
      ck(!c);
    }
  }
  template <class Box> void tile(int u, int start, int n, Box &r) {
    vector<Tiny> values(N[1] + aux[u].size()), rhs(N[2 * u]);
    int top = levels[1][free[start + n - 1]], bottom = levels[1][free[start]];
    for (int k = 0; k < n; k++) {
      auto &g = values[free[start + k]];
      g.resize(n);
      g[k] = 1;
    }
    Batch b(n);
    vector<Batch> stack(64, Batch(n));
    vector<unsigned char> done(aux[u].size());
    auto value = [&](auto &&self, int i, int depth) -> Tiny const & {
      if (i < N[1])
        return values[i];
      int a = i - N[1];
      if (done[a] == 2)
        return values[i];
      ck(!done[a] && depth < 64);
      done[a] = 1;
      auto &buf = stack[depth];
      for (auto e : aux[u][a])
        buf.add(e.a, self(self, e.i, depth + 1));
      buf.emit(values[i]);
      done[a] = 2;
      return values[i];
    };
    for (int h = u ? bottom : top; h >= 0 && h < int(cells.size()); h += u ? 1 : -1) {
      auto &c = cells[h];
      auto &steps = c.steps[u];
      bool live = !c.free.empty() && h >= bottom && h <= top;
      for (auto &t : steps) {
        for (auto e : all[u][t.j])
          if (int(e.i) >= N[1] || levels[1][e.i] != h)
            b.add(e.a, value(value, e.i, 0));
        for (auto e : t.lower)
          b.add(e.a, rhs[e.i]);
        b.emit(rhs[t.j]);
        if (!rhs[t.j].empty())
          live = true;
      }
      if (!live)
        continue;
      for (auto it = steps.rbegin(); it != steps.rend(); ++it) {
        auto &t = *it;
        b.add(1, rhs[t.j]);
        for (auto e : t.upper)
          b.add(e.a, values[e.i]);
        b.emit(values[t.i], t.scale);
      }
      for (auto &t : steps)
        Tiny{}.swap(rhs[t.j]);
    }
    int rows = r.size();
    vector<Wide> p(rows, Wide(n));
    V times(rows);
    uint64_t seed = 1477360911u;
    auto rnd = [&]() {
      seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
      return uint32_t(seed >> 32);
    };
    for (int j = 0; j < N[2 * u]; j++) {
      unsigned i[5], c[5];
      for (int k = 0; k < 5; k++) {
        i[k] = rnd() % rows;
        c[k] = 1 + rnd() % (P - 1);
      }
      int h = levels[2 * u][j];
      if (u ? h < bottom : h > top)
        continue;
      for (auto e : all[u][j])
        b.add(e.a, value(value, e.i, 0));
      if (!b.finish())
        continue;
      ck(!chosen[u][j]);
      for (int k = 0; k < n; k++)
        if (b.buf[k])
          ck((partial && h == levels[1][free[start + k]]) ||
             (u ? h > levels[1][free[start + k]] : h < levels[1][free[start + k]]));
      for (int k = 0; k < 5; k++) {
        auto &g = p[i[k]];
        if (times[i[k]]++ == 32000) {
          for (auto &v : g)
            v %= P;
          times[i[k]] = 1;
        }
        for (int a = 0; a < n; a++)
          g[a] += c[k] * b.buf[a];
      }
    }
    for (int j = 0; j < rows; j++)
      for (int k = 0; k < n; k++)
        r[j][start + k] = p[j][k] % P;
  }
  int gain(int u, int width) {
    int n = free.size();
    if (!n)
      return 0;
    vector<Tiny> r(n + 64, Tiny(n));
    for (int i = 0; i < n; i += width) {
      tile(u, i, min(width, n - i), r);
      cerr << "tile " << u << " " << i << " " << n << " " << peak() << " " << elapsed()
           << endl;
      ck(peak() < 2500);
    }
    vector<Tiny> piv(n);
    int k = 0;
    for (auto &line : r) {
      if (u)
        reverse(line.begin(), line.end());
      Wide v(line.begin(), line.end());
      for (int j = 0; j < n; j++) {
        int a = v[j] % P;
        if (!a)
          continue;
        if (piv[j].empty()) {
          auto &g = piv[j];
          g.resize(n - j);
          int s = inv(a);
          for (int t = j; t < n; t++)
            g[t - j] = (v[t] % P) * s % P;
          int l = cells[levels[1][free[u ? n - 1 - j : j]]].L;
          counts[l][1 + u]++;
          k++;
          break;
        }
        auto &g = piv[j];
        int c = P - a;
        for (int t = j + 1; t < n; t++)
          v[t] += c * g[t - j];
      }
    }
    return k;
  }
  void run(int width) {
    factor();
    if (!free.empty()) {
      ck(free.size() < 32000);
      for (int u = 0; u < 2; u++)
        if (want(u))
          generate(u);
      if (!side)
        probes();
      for (auto &z : basis)
        Basis{}.swap(z);
    }
    int q[2] = {0, 0};
    for (int u = 0; u < 2; u++)
      if (want(u))
        q[u] = gain(u, width);
    cout << "extra " << q[0] << " " << q[1] << " remain " << int(free.size()) - q[0] - q[1]
         << endl;
    for (auto &[l, c] : counts) {
      int left = c[0] - c[1] - c[2];
      ck(left >= 0);
      cout << "level " << l << " " << c[0] << " " << c[1] << " " << c[2] << " " << left
           << endl;
    }
  }
};
void coeffs(int limit) {
  for (int i = 1; i < 96; i++)
    invs[i] = inv(i);
  for (int t : {A, D, Y})
    for (int a = 0; a <= limit; a++)
      for (int b = (t == Y); a + b <= limit; b++) {
        Id g = code(t, a, b);
        if (g == X || g == J || g == B || g == F)
          continue;
        for (int k = 0; k <= 2; k++)
          for (auto const &[w, c] : deriv(g, k, limit, true)) {
            cout << int(g) << " " << k << " " << c;
            for (auto h : w)
              cout << " " << int(h);
            cout << "\n";
          }
      }
}
#ifndef REGULAR_LIBRARY
int main(int argc, char **argv) {
  if (argc == 3 && string(argv[1]) == "--coefficients") {
    coeffs(stoi(argv[2]));
    return 0;
  }
  if (argc < 11)
    return counts(argc, argv);
  auto p = args(argc, argv);
  int side = stoi(argv[10]), width = argc > 11 ? stoi(argv[11]) : 128;
  ck(abs(side) <= 1 && width > 0);
  for (int k = 1; k < 96; k++)
    invs[k] = inv(k);
  if (argc > 12) {
    radial_height = stoi(argv[12]);
    ck(radial_height >= 0 && radial_height <= 3 &&
       ((p.n == 6 || p.n == 7) && p.lo <= -20 && p.hi >= 20 && p.T <= 11 && p.T >= 7 &&
        (p.h + p.n == 7 || p.h + p.n == 3) && p.pmin == 1 && p.pmax >= 40));
  }
  if (argc > 13) {
    variation_count = stoi(argv[13]);
    ck(variation_count == 1 && p.n == 6 && p.hi >= 30 &&
       ((p.T == 7 && p.h == 1) || (p.T == 11 && p.h == -3)));
  }
  Transfer tc(p, side);
  tc.run(width);
  cerr << "end " << peak() << " " << elapsed() << endl;
}
#endif
