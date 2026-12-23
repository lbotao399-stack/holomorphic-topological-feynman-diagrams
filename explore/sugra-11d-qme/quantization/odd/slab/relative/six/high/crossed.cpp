#include "../three/maps.hpp"
#ifdef NDEBUG
#error "Assertions are required"
#endif
map<Shape, int> estimates;
map<Row, int> goals;
Row parse(string s) {
  Row x;
  for (char a : s)
    x.push_back(a - '0');
  return x;
}
void read_dims() {
  int d, r, h, n;
  string a, b;
  // Trial counts, in lexicographic order of excess profiles.
  for (auto [key, num] : map<string, int>{{"1111134", 5},
                                          {"1111224", 18},
                                          {"1111233", 46},
                                          {"1112223", 109},
                                          {"1122222", 25},
                                          {"11111115", 3},
                                          {"11111124", 152},
                                          {"11111133", 137},
                                          {"11111223", 1280},
                                          {"11112222", 838}})
    goals[parse(key)] = num;
  ifstream f("d6");
  while (f >> d >> r >> h >> a >> b >> n)
    if (d == 6 && r >= 5 && h >= 7 && h <= 9)
      estimates[{d, parse(a + b), r}] = abs(n);
  assert(!estimates.empty() && !goals.empty());
}
int length(int a) { return __builtin_popcount((unsigned)a); }
int parity(const Row &p) {
  int s = 1;
  for (size_t i = 0; i < p.size(); ++i)
    for (size_t j = 0; j < i; ++j)
      if (p[i] < p[j])
        s = -s;
  return s;
}
Row permute(int n) {
  Row v(n);
  iota(v.begin(), v.end(), 0);
  for (int i = 1; i < n; i++)
    swap(v[i], v[gen() % (i + 1)]);
  return v;
}
struct Bundle {
  Row x;
  int h, k, n = 0;
  map<Shape, Basis> base;
  set<uint64_t> seen;
  Bundle(Row a) : x(a), h(a.size()), k(h) {
    for (int mask = 0; mask < 1 << h; mask++)
      if (length(mask) == 5 || length(mask) == 6) {
        Row w;
        for (int t : {0, 1})
          for (int i = 0; i < h; i++)
            if ((mask >> i & 1) == t)
              w.push_back(x[i]);
        Shape g{6, w, length(mask)};
        base.try_emplace(g, g);
      }
  }
  bool generate() {
    int r = 5;
    if (h >= 8 && gen() % 6 == 0)
      r = 6;
    int nw = r == 6 || (gen() % 4 == 0) ? 2 : 1;
    assert(h >= r + nw);
    // Pair the two identical potential polarizations with k in distinct
    // determinants or via alternating bilinears on pairs of vector slots.
    Row p = permute(h);
    Row w(20 + h, -1), fill(4), masks(4), costs = x;
    for (int &z : costs)
      z++;
    auto put = [&](int i, int j) {
      if (j < 4) {
        masks[j] |= 1 << i;
        w[5 * j + fill[j]++] = i;
      } else
        w[16 + j] = i;
      if (i < h)
        --costs[i];
    };
    for (int i = 0; i < r; i++)
      put(k, 4 + p[i]);
    for (int i = 0; i < nw; i++)
      put(k + 1, 4 + p[r + i]);
    if (r == 5)
      put(k, 0);
    if (nw == 1)
      put(k + 1, 0);
    Row priority = permute(h);
    if (gen() % 5)
      stable_sort(priority.begin(), priority.end(),
                  [&](int i, int j) { return costs[i] > costs[j]; });
    for (int i : priority)
      while (costs[i]) {
        int opts[32], nr = 0;
        for (int j = 0; j < 4; j++)
          if (!(masks[j] >> i & 1))
            for (int q = fill[j]; q < 5; q++)
              opts[nr++] = j;
        for (int j = 0; j < h; j++)
          if (i != j && w[20 + j] < 0)
            opts[nr++] = 4 + j;
        if (!nr)
          return false;
        put(i, opts[gen() % nr]);
      }
    assert(*min_element(w.begin(), w.end()) >= 0);
    // Each choice of the two terms in a bilinear can change the
    // distinguished profile. Regroup before sorting equal-order slots.
    map<Shape, vector<pair<Move, int>>> terms;
    for (int mask = 0; mask < 1 << nw; mask++) {
      Row l = w;
      for (int t = 0; t < nw; t++)
        if (mask >> t & 1)
          swap(l[20 + p[t]], l[20 + p[r + t]]);
      Row pos(h + 3);
      iota(pos.begin(), pos.end(), 0);
      Row weights;
      for (int t : {0, 1})
        for (int i = 0; i < h; i++)
          if ((l[20 + i] == k) == t) {
            pos[i] = weights.size();
            weights.push_back(x[i]);
          }
      Shape g{6, weights, r};
      auto &part = terms[g];
      auto &b = base.at(g);
      int pref = parity(pos) * sign(length(mask));
      for (const auto &a : b.perms) {
        int s = pref * parity(a);
        Move v{};
        for (int j = 0; j < 20; j++) {
          int i = a[pos[l[j]]];
          auto &m = v.masks[j / 5];
          s *= sign(length(m >> (i + 1)));
          m |= 1 << i;
        }
        sort(v.masks.begin(), v.masks.end());
        for (int i = 0; i < h; i++)
          v.pairs[a[pos[i]]] = a[pos[l[20 + i]]];
        part.push_back({v, s});
      }
    }
    map<Shape, Column> cols;
    uint64_t id = 0;
    int norm = 0;
    for (auto &[g, seq] : terms) {
      sort(seq.begin(), seq.end());
      auto &b = base.at(g);
      auto &c = cols[g];
      id = id * 1000003 + g.r;
      for (int y : g.x)
        id = id * 1000003 + y;
      for (size_t i = 0; i < seq.size();) {
        auto &v = seq[i].first;
        int s = 0;
        do {
          s += seq[i++].second;
        } while (i < seq.size() && seq[i].first == v);
        s = md(s);
        if (!s)
          continue;
        if (!norm)
          norm = inv(s);
        Term t{};
        for (int j = 0; j < 4; j++)
          t.id[j] = b.positions[v.masks[j]];
        for (int j = 0; j < h; j++)
          t.id[j + 4] = j * b.m() + v.pairs[j];
        t.factor = logs.L[md(s * norm)];
        for (int j = 0; j < h + 4; j++)
          id = id * 1000003 + t.id[j];
        id = id * 1000003 + t.factor;
        c.push_back(t);
      }
    }
    if (!norm || !seen.insert(id).second)
      return false;
    for (auto &[g, b] : base)
      b.cols.push_back(std::move(cols[g]));
    n++;
    return true;
  }
  void reduce() {
    int probes = 0;
    map<Shape, int> cap;
    for (auto &[g, b] : base) {
      if (all_of(b.cols.begin(), b.cols.end(),
                 [](auto &c) { return c.empty(); }))
        continue;
      cap[g] = estimates[g] * 11 / 10 + 30;
      probes += cap[g];
    }
    Matrix res(n, probes);
    int mult[W];
    fill(mult, mult + W, 1);
    int off = 0;
    for (auto &[g, m] : cap) {
      auto &b = base.at(g);
      for (int i = 0; i < m; i += W) {
        int len = min(m - i, W);
        for (int j = 0; j < len; j++)
          b.load(sample(b), j);
        b.eval(1, mult, res, 0, off + i, len);
      }
      off += m;
    }
    Matrix tr(probes, n);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < probes; j++)
        tr.a[j][i] = res.a[i][j];
    auto selected = tr.rank();
    long long t = 0;
    for (auto &[g, b] : base) {
      vector<Column> v;
      for (int j : selected) {
        t += b.cols[j].size();
        v.push_back(std::move(b.cols[j]));
      }
      b.cols.swap(v);
    }
    cerr << "basis ";
    for (int a : x)
      cerr << a;
    cerr << " " << n << " -> " << selected.size() << "/" << goals[x]
         << " terms " << t << " " << timer() << endl;
    n = selected.size();
  }
  void build() {
    int goal = goals.at(x);
    for (int round = 0; round < 8 && n < goal; round++) {
      int aim = n + max({60, 2 * (goal - n), goal / 3});
      for (int i = 0; i < 100 * aim && n < aim; i++)
        generate();
      if (!n)
        break;
      reduce();
    }
    for (auto it = base.begin(); it != base.end();) {
      auto &cs = it->second.cols;
      if (all_of(cs.begin(), cs.end(), [](auto &c) { return c.empty(); }))
        it = base.erase(it);
      else
        ++it;
    }
  }
};
int main(int argc, char **argv) {
  assert(argc == 2);
  read_dims();
  int h = atoi(argv[1]);
  assert(h == 7 || h == 8);
  vector<Bundle> all;
  int total = 0;
  for (auto &[x, n] : goals)
    if ((int)x.size() == h) {
      all.emplace_back(x);
      all.back().build();
      total += all.back().n;
    }
  cerr << "columns " << total << " seconds " << timer() << endl;

  int height = 0;
  map<Shape, int> tests;
  for (auto &[g, n] : estimates)
    if (g.h() == h + 1) {
      height += (tests[g] = n / (h == 7 ? 1 : 2) + 20);
    }
  Matrix results(total, height);
  int at = 0;
  for (auto &[g, m] : tests) {
    auto p = plans(g);
    vector<Waves> w(m);
    for (auto &s : w)
      s = sample(g);
    int offset = 0;
    for (auto &c : all) {
      for (auto &[t, b] : c.base)
        if (p.count(t))
          diff(b, g, p.at(t), results, offset, at, m, w);
      offset += c.n;
    }
    at += m;
    cerr << "diff " << g << " " << m << " " << timer() << endl;
  }
  int rank = results.rank().size();
  cout << "h " << h << " d 6 r 5+6 probes " << total << " rank " << rank
       << endl;
  assert(rank == (h == 7 ? 201 : 2209));
}
