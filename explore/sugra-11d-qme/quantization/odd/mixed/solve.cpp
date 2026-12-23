#include "../../quadratic/regular/pivot.hpp"
#include "panels.hpp"
#ifdef NDEBUG
#error "Assertions are required"
#endif
// The two translation duals and the five simple poles are implicit.
using Word = u16string;
struct Weight {
  int E, e, m;
  auto operator<=>(const Weight &) const = default;
  Weight operator+(const Weight &y) const {
    return {E + y.E, e + y.e, m + y.m};
  }
  Weight operator-(const Weight &y) const {
    return {E - y.E, e - y.e, m - y.m};
  }
};
struct Op {
  int i, j, c;
  Word f;
};
int n, l;
vector<Weight> wt;
vector<int> charge;
vector<vector<Op>> table;
using Key = array<int, 2>;
using Words = vector<Word>;
using Groups = map<Key, Words>;
map<Weight, Words> poly;
int maxE = 19, maxe = 21;
int phase(int t) { return (t & 1) ? -1 : 1; }
void read() {
  cin >> n >> l;
  wt.resize(n + l);
  charge.resize(n + l);
  table.resize(n + l);
  for (int i = 0; i < n + l; i++) {
    char name;
    int a, b, deg;
    auto &v = wt[i];
    cin >> v.E >> v.e >> v.m >> charge[i] >> deg >> name >> a >> b;
    if (i >= n && i < n + 5)
      wt[i] = Weight{} - wt[i];
  }
  int i, j, k, c;
  int s;
  while (cin >> i >> j >> k >> c >> s) {
    Word t;
    while (s--) {
      int y;
      cin >> y;
      t.push_back(y);
    }
    table[k].push_back({i, j, c, t});
  }
}
void polynomials(int i, Weight w, Word &v) {
  poly[w].push_back(v);
  for (int j = i; j < n + l; j++) {
    Weight q = w + wt[j];
    if (q.E > maxE || q.e > maxe)
      break;
    v.push_back(j);
    polynomials(j, q, v);
    v.pop_back();
  }
}
bool has(const Word &w, int i) { return binary_search(w.begin(), w.end(), i); }
int pw(const Word &w, int i) {
  auto p = equal_range(w.begin(), w.end(), i);
  return int(p.second - p.first);
}
int leading(const Word &a) {
  if (has(a, n + 1) && has(a, n + 5))
    return 0;
  if (has(a, n + 3) && has(a, n + 8))
    return 1;
  return -1;
}
struct Space {
  int T, D, k, K;
  Groups blocks;
  long long total = 0;
  Space(int t, int d, int r, int u = 100) : T(t), D(d), k(r), K(u) {
    if (k < 2)
      return;
    Weight b = {7 * T - 3 * (D - 11), 5 * T - (D - 11), 0};
    for (int i : {0, 1, n, n + 1, n + 2, n + 3, n + 4})
      b = b - wt[i];
    Word v;
    ghosts(v, 2, k - 2, b);
  }
  void ghosts(Word &v, int at, int len, Weight rem) {
    if (!len) {
      if (rem.E >= 0 && rem.e >= 0)
        poles(v, n, rem);
      return;
    }
    for (int i = at; i < n; i++) {
      // weights are ordered by E, then e
      Weight w = rem - wt[i];
      if (w.E < 0 && wt[i].E >= 0)
        break;
      if (w.e < -2)
        continue;
      v.push_back(i);
      ghosts(v, i + 1, len - 1, w);
      v.pop_back();
    }
  }
  void poles(Word &v, int at, Weight rem) {
    if (auto p = poly.find(rem); p != poly.end())
      for (auto &y : p->second) {
        Word a = v + y;
        if (leading(a) >= 0)
          continue;
        int L = -5, c = -1;
        for (int j = n; j < n + 5; j++)
          c -= charge[j];
        for (int i : a) {
          int s = (i >= n && i < n + 5) ? -1 : 1;
          c += s * charge[i];
          if (i >= n)
            L += s;
        }
        blocks[{L, c}].push_back(a);
        total++;
      }
    for (int j = at; j < n + 5; j++) {
      if (j == n + 4 && pw(v, n + 4) + 1 >= K)
        continue;
      Weight w = rem - wt[j];
      if (w.E < 0 || w.e < 0)
        continue;
      v.push_back(j);
      poles(v, j, w);
      v.pop_back();
    }
  }
};
void put(Word &w, int i) { w.insert(lower_bound(w.begin(), w.end(), i), i); }
void take(Word &w, int i) {
  auto p = lower_bound(w.begin(), w.end(), i);
  check(p != w.end() && *p == i);
  w.erase(p);
}
int ext(Word &w, int i) {
  auto it = lower_bound(w.begin(), w.end(), i);
  if (it != w.end() && *it == i)
    return 0;
  int s = phase(it - w.begin());
  w.insert(it, i);
  return s;
}
int length(const Word &w) {
  int x = -5;
  for (int j : w)
    if (j >= n)
      x += j < n + 5 ? -1 : 1;
  return x;
}
int highest;
using Terms = vector<pair<Word, int>>;
Terms step(const Word &w, int which = -1) {
  Terms out;
  // All terms on the top translation row, or just the action of one
  // translation.
  auto contribution = [&](int j, int mult) {
    if (!mult)
      return;
    bool gh = j < n;
    int L = length(w);
    int pos = gh ? int(lower_bound(w.begin(), w.end(), j) - w.begin()) : 0;
    for (auto &[i, r, c, f] : table[j]) {
      if (int(f.size()) > highest - L + (!gh))
        continue;
      bool trace = gh && j < 2;
      // Trace on the common exterior line of the two translations.
      if (trace) {
        if (which >= 0 || i != j || r < 2)
          continue;
      } else if (which == -1 ? i < 2 : i != which)
        continue;
      Word u = w;
      int a = c * mult;
      if (gh) {
        if (trace)
          a = -a * ext(u, r);
        else {
          check(r >= 2);
          take(u, j);
          a *= phase(pos) * ext(u, r);
        }
      } else {
        if (j < n + 5)
          put(u, j);
        else
          take(u, j);
      }
      if (which == -1 && !trace)
        a *= ext(u, i);
      if (!a)
        continue;
      for (int x : f) {
        if (x < n + 5) {
          if (!has(u, x)) {
            a = 0;
            break;
          }
          take(u, x);
        } else
          put(u, x);
      }
      if (a)
        out.emplace_back(std::move(u), md(a));
    }
  };
  for (int i = 0; i < 2; i++)
    contribution(i, 1);
  for (int i = n; i < n + 5; i++)
    contribution(i, -1 - pw(w, i));
  for (int j = 0; j < (int)w.size();) {
    int i = w[j];
    int before = j;
    while (j < int(w.size()) && w[j] == i)
      j++;
    if (i < n || i >= n + 5)
      contribution(i, j - before);
  }
  return out;
}
struct Projection {
  const Words &to;
  unordered_map<Word, int> rows;
  unordered_map<Word, Col> memo;
  int lap = 0;
  Projection(const Words &y) : to(y) {
    for (int j = 0; j < (int)to.size(); j++)
      check(rows.emplace(to[j], j).second);
  }
  void project(Col &res, const Word &w, int scale) {
    int l = leading(w);
    if (l < 0) {
      auto x = rows.find(w);
      if (x == rows.end()) {
        cerr << "missing";
        for (int t : w)
          cerr << " " << t;
        cerr << endl;
        abort();
      }
      res.emplace_back(x->second, scale);
      return;
    }
    // Replace a leading product using the entire translation equation.
    if (!memo.count(w)) {
      Word g = w;
      take(g, n + (l ? 3 : 1));
      take(g, n + (l ? 8 : 5));
      int m = 0;
      auto p = step(g, l);
      Col answer;
      for (auto &[v, x] : p)
        if (v == w)
          m += x;
      check(md(m));
      int a = -inv(md(m));
      check(++lap < 100);
      for (auto &[v, x] : p)
        if (v != w)
          project(answer, v, md(a * x));
      --lap;
      combine(answer);
      memo[w] = std::move(answer);
    }
    for (auto [i, c] : memo.at(w))
      res.emplace_back(i, md(c * scale));
  }
  Mat differential(const Words &from) {
    Mat m;
    for (auto &w : from) {
      Col c;
      for (auto &[v, a] : step(w))
        project(c, v, a);
      combine(c);
      m.push_back(std::move(c));
    }
    return m;
  }
};
int rankcalc(Mat &a, V &used, bool tr) {
  int m = used.size();
  Sparse gauss(a, used);
  while (gauss.choice() < 20000 && gauss.cost < 12000000)
    gauss.step(used, nullptr);
  int cols = 0;
  V ix(m, -1);
  for (auto &v : gauss.col)
    if (!v.empty())
      cols++;
  int rows = 0;
  for (int i = 0; i < m; i++)
    if (gauss.degree[i])
      ix[i] = rows++;
  if (rows && cols) {
    cerr << "dense " << rows << "x" << cols << " after " << gauss.rank << endl;
    check(1LL * rows * cols < 1500000000);
    dense::Matrix B(tr ? cols : rows, tr ? rows : cols);
    int j = 0;
    for (auto &v : gauss.col)
      if (!v.empty()) {
        for (auto [i, c] : v)
          if (tr)
            B.a[j][ix[i]] = c;
          else
            B.a[ix[i]][j] = c;
        j++;
      }
    auto pi = B.rank();
    gauss.rank += pi.size();
    if (tr)
      for (int i = 0; i < m; i++)
        if (ix[i] >= 0 && binary_search(pi.begin(), pi.end(), ix[i]))
          used[i] = 1;
  }

  return gauss.rank;
}
using Byte = uint8_t;
using Data = vector<vector<Byte>>;
int diagonal(int h, const Mat &a, const V &la, const V &lb, V &mask, int side) {
  V ix, rev(lb.size(), -1);
  for (int i = 0; i < int(lb.size()); i++)
    if (lb[i] == h && !mask[i]) {
      rev[i] = ix.size();
      ix.push_back(i);
    }
  Mat block;
  for (int j = 0; j < int(a.size()); j++)
    if (la[j] == h) {
      Col c;
      for (auto [i, t] : a[j])
        if (rev[i] >= 0)
          c.emplace_back(rev[i], t);
      block.push_back(std::move(c));
    }
  V used(ix.size());
  int x = rankcalc(block, used, true);
  for (int i = 0; i < int(ix.size()); i++)
    if (used[i])
      mask[ix[i]] = side;
  check(accumulate(used.begin(), used.end(), 0) == x);
  return x;
}
void addto(vector<Byte> &dst, const vector<Byte> &src, int c) {
  if (!c || src.empty())
    return;
  check(dst.size() == src.size());
  for (int i = 0; i < int(dst.size()); i++)
    dst[i] = (dst[i] + c * src[i]) % P;
}
// On one side impose an equation from each successive endpoint word.
// Transfer a basis of all solutions, keeping opposite pivot entries zero.
int travel(const Mat &a, const V &la, const V &lb, const V &mask, int side,
           int low, int high) {
  int m = lb.size(), total = 0, dim = 0;
  Data basis(m);
  for (int h = side == 1 ? high : low; h >= low && h <= high;
       h += side == 1 ? -1 : 1) {
    V ix, rev(m, -1), eq;
    for (int i = 0; i < m; i++)
      if (lb[i] == h && (!mask[i] || mask[i] == side)) {
        rev[i] = ix.size();
        ix.push_back(i);
      }
    int n = ix.size();
    total += n;
    Mat block;
    Data rhs;
    for (int j = 0; j < int(a.size()); j++)
      if (la[j] == h) {
        Col c;
        vector<Byte> b(dim);
        for (auto [i, t] : a[j]) {
          if (lb[i] != h) {
            check(side == 1 ? lb[i] > h : lb[i] < h);
            addto(b, basis[i], t);
          } else if (rev[i] >= 0)
            c.emplace_back(rev[i], t);
        }
        block.push_back(std::move(c));
        rhs.push_back(std::move(b));
        eq.push_back(j);
      }
    V used(n), piv(eq.size());
    Sparse gauss(block, used);
    Solve sv;
    sv.links.resize(eq.size());
    while (gauss.choice() < 20000 && gauss.cost < 12000000)
      gauss.step(used, &sv);
    for (auto &p : sv.history) {
      for (auto [j, t] : sv.links[p.j]) {
        check(piv[j]);
        addto(rhs[p.j], rhs[j], t);
      }
      piv[p.j] = 1;
    }
    V unk(n, -1), cols;
    int nv = 0;
    for (int i = 0; i < n; i++)
      if (!used[i])
        unk[i] = nv++;
    for (int j = 0; j < int(eq.size()); j++)
      if (!piv[j]) {
        for (auto [k, t] : sv.links[j]) {
          check(piv[k]);
          addto(rhs[j], rhs[k], t);
        }
        if (gauss.col[j].empty() &&
            none_of(rhs[j].begin(), rhs[j].end(), [](int x) { return x != 0; }))
          continue;
        cols.push_back(j);
      }
    cerr << "step " << side << " " << h << " sparse " << gauss.rank << " dense "
         << cols.size() << "x" << nv << "+" << dim << " " << dense::timer()
         << endl;
    check(int64_t(cols.size()) * (nv + dim) < 950000000);
    dense::Matrix z(cols.size(), nv + dim), sol(0, 0);
    for (int k = 0; k < int(cols.size()); k++) {
      int j = cols[k];
      for (auto [i, t] : gauss.col[j]) {
        check(unk[i] >= 0);
        z.a[k][unk[i]] = t;
      }
      copy(rhs[j].begin(), rhs[j].end(), z.a[k].begin() + nv);
    }
    int add = gauss.rank + z.rank(&sol).size();
    int more = sol.cols();
    check(add + more == dim + n);
    cout << "transfer " << side << " " << h << " variables " << n << " carry "
         << dim << " newrank " << add << " next " << more << endl;
    auto apply = [&](vector<Byte> &row) {
      if (row.empty())
        return;
      vector<Byte> b(more);
      for (int i = 0; i < dim; i++)
        if (row[i])
          addto(b, sol.a[nv + i], row[i]);
      row = std::move(b);
    };
    for (auto &v : basis)
      apply(v);
    for (int i = 0; i < n; i++)
      if (unk[i] >= 0)
        basis[ix[i]] = sol.a[unk[i]];
    for (auto it = sv.history.rbegin(); it != sv.history.rend(); it++) {
      auto &p = *it;
      auto &v = rhs[p.j];
      apply(v);
      if (!dim)
        v.resize(more);
      int scale = 0;
      for (auto [i, t] : p.col) {
        if (i == p.i)
          scale = t;
        else
          addto(v, basis[ix[i]], t);
      }
      scale = P - inv(scale);
      for (auto &t : v)
        t = (scale * t) % P;
      basis[ix[p.i]] = std::move(v);
    }
    for (int j : eq) {
      vector<Byte> x(more);
      for (auto [i, t] : a[j])
        addto(x, basis[i], t);
      check(none_of(x.begin(), x.end(), [](int z) { return z != 0; }));
    }
    dim = more;
  }
  return total - dim;
}

int main(int argc, char **argv) {
  check(argc == 2);
  read();
  int k = atoi(argv[1]), D = 15, T = 4;
  check(k == 4 || k == 8 || k == 12);
  int lim = 100;
  maxE = 7 * T - 3 * (D - 12);
  maxe = 5 * T - (D - 12) + 4;
  Word v;
  polynomials(n + 5, {}, v);
  Space A(T, D - 1, k - 1, lim), B(T, D, k, lim), C(T, D + 1, k + 1, lim);
  cerr << "dims " << k << " " << A.total << " " << B.total << " " << C.total
       << endl;
  if (k > 4) {
    int x = 0, y = 0;
    for (auto &[key, b] : B.blocks) {
      highest = key[0];
      auto &a = A.blocks[key];
      auto &c = C.blocks[key];
      Mat left = Projection(b).differential(a),
          right = Projection(c).differential(b);
      product(left, right, c.size());
      V u(b.size()), v(c.size());
      int i = rankcalc(left, u, false), j = rankcalc(right, v, false);
      check(i + j == int(b.size()));
      x += i;
      y += j;
      cout << "length " << highest << " middle " << b.size() << " in " << i
           << " out " << j << endl;
    }
    cout << "count " << k << " total " << B.total << " in " << x << " out " << y
         << " deficit " << B.total - x - y << endl;
    return 0;
  }
  int low = -3;
  highest = 2;
  auto all = [&](Space &s) {
    Words z;
    for (auto &[key, b] : s.blocks)
      if (low <= key[0] && key[0] <= highest)
        z.insert(z.end(), b.begin(), b.end());
    return z;
  };
  auto a = all(A), b = all(B), c = all(C);
  int m = b.size();
  check(int(a.size()) == A.total && m == B.total && int(c.size()) == C.total);

  {
    cerr << "start " << low << " " << highest << " " << a.size() << " " << m
         << " " << c.size() << endl;
    Mat left = Projection(b).differential(a);
    Mat right = Projection(c).differential(b);
    product(left, right, c.size());
    cerr << "square zero " << dense::timer() << endl;
    auto ln = [](const Words &w) {
      V d;
      for (auto &a : w)
        d.push_back(length(a));
      return d;
    };
    auto rt = transpose(right, c.size());
    auto la = ln(a), lb = ln(b), lc = ln(c);
    V mask(m);
    for (int h = low; h <= highest; h++) {
      int i = diagonal(h, left, la, lb, mask, 1);
      int j = diagonal(h, rt, lc, lb, mask, 2);
      int t = count(lb.begin(), lb.end(), h);
      cout << "length " << h << " middle " << t << " in " << i << " out " << j
           << " left " << t - i - j << endl;
    }
    int x = travel(left, la, lb, mask, 1, low, highest);
    int y = travel(rt, lc, lb, mask, 2, low, highest);
    check(x == 40376 && y == 38689 && m == 79079);
    cout << "block " << low << " " << highest << " " << a.size() << " " << m
         << " " << c.size() << " " << x << " " << y << " " << m - x - y << endl;
  }
}
