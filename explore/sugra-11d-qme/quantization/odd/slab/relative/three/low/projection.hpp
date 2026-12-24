#pragma once
// Restrict the retained rows to combinations whose first-sector components
// can be extended through the alternating two-mark probes.
int intersect(Stream &all, const Matrix &alternating) {
  assert(all.outer && all.K.first == 0);
  all.K.merge();
  Matrix &source = all.K.layers.front().L;
  int n = all.outer->K.rows(), m = source.rows(), k = alternating.rows();
  assert(alternating.n == n);
  Matrix equations(n, m + k);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < m; j++)
      equations.a[i][j] = source.a[j][i];
    for (int j = 0; j < k; j++)
      equations.a[i][m + j] = alternating.a[j][i];
  }
  Matrix kernel(0, 0);
  int total_rank = equations.rank(&kernel).size();
  int extra = total_rank - k;
  assert(extra >= 0 && kernel.rows() == m - extra);
  Matrix retained(kernel.rows(), source.n);
  add_product(retained, kernel, 0, source, 0);
  source = std::move(retained);
  return extra;
}

// Test the old kernel modulo every possible column on these three-mark rows.
struct Projection {
  Stream mixed{8, 11, 0, 0}, sym{8, 30, 0, 0}, both{8, 21, 0, 0};
  int cols = 0, count = 0;
  vector<pair<Shape, int>> targets;
  void include(Stream &s, int cut, ostream &out) {
    int trial = 0, before = cols, nt = count;
    for (auto &[g, n] : s.all) {
      if (g.x.back() < cut)
        continue;
      if (g.h() == 9) {
        targets.push_back({g, n + 12});
        count += n + 12;
      }
      if (g.h() != 8)
        continue;
      bool ok = false;
      for (int j = 0; j < 10 && !ok; j++) {
        gen.seed(1930281 + s.sector * 10000 + 1000 * j + trial);
        Basis b(g);
        b.build(n, n + n / 8 + 80 + j * 64);
        assert(int(b.cols.size()) <= n);
        if (int(b.cols.size()) == n) {
          s.start[g] = cols;
          s.bases.push_back(std::move(b));
          cols += n;
          ok = true;
        }
      }
      if (!ok) {
        cerr << "basis deficit " << g << endl;
        exit(1);
      }
      trial++;
    }
    out << "sector " << s.sector << " blocks " << trial << " columns "
        << cols - before << " rows " << count - nt << endl;
  }
  void run(Stream &prev, int cut, ostream &out, bool all) {
    include(sym, cut, out);
    int rs = count, cs = cols;
    if (all) {
      include(mixed, cut, out);
      include(both, cut, out);
    }
    int pad = (cols + 159) / 160 * 160;
    auto &old = *prev.outer;
    auto &xy = prev.K.layers.front().L;
    auto &initial = old.K.layers.front().L;
    Matrix x(xy.rows(), initial.n);
    add_product(x, xy, 0, initial, 0);
    Matrix T(count, pad + xy.rows());
    int cursor = 0;
    gen.seed(8243923);
    for (auto &[g, n] : targets) {
      cerr << "start " << g << " " << n << " " << timer() << endl;
      auto &same = g.p == 3 ? sym : (g.p == 1 ? mixed : both);
      auto plan = plans(g);
      struct Work {
        Basis *b;
        int off;
        vector<Action> *actions;
      };
      vector<Work> jobs;
      vector<unique_ptr<Basis>> owned;
      for (auto &b : same.bases)
        for (auto &[s, actions] : plan)
          if (possible(b, s)) {
            int off = same.start.at(b);
            if (b == s)
              jobs.push_back({&b, off, &actions});
            else {
              auto t = make_unique<Basis>(static_cast<const Shape &>(b));
              if (reassign(b, s, *t)) {
                jobs.push_back({t.get(), off, &actions});
                owned.push_back(std::move(t));
              }
            }
          }
      Cross first, second, extraA, extraB;
      first.enter(g, old.bases, old.start);
      second.enter(g, prev.bases, prev.start);
      if (g.p == 2 && g.q == 1) {
        extraA.enter(g, mixed.bases, mixed.start);
        extraB.enter(g, sym.bases, sym.start);
      }
      for (int at = 0; at < n; at += TILE) {
        int len = min(n - at, TILE);
        vector<Waves> waves(len);
        for (auto &w : waves)
          w = sample(g);
        auto accumulate = [&](int off, const Matrix &v) {
          for (int i = 0; i < v.rows(); i++)
            for (int j = 0; j < len; j++) {
              auto &t = T.a[cursor + at + j][off + i];
              t = md(t + v.a[i][j]);
            }
        };
        for (auto &j : jobs) {
          Matrix v(j.b->cols.size(), len);
          diff(*j.b, *j.actions, v, waves);
          accumulate(j.off, v);
        }
        for (auto *solver : {&extraA, &extraB})
          for (auto &j : solver->jobs) {
            Matrix v(j.b->cols.size(), len);
            crossdiff(*j.b, j.hidden, g, j.actions, v, waves);
            accumulate(j.offset, v);
          }
        auto a = first.evaluate(g, waves, x), b = second.evaluate(g, waves, xy);
        accumulate(pad, a);
        accumulate(pad, b);
      }
      cursor += n;
      if (all && cursor == rs) {
        const int gap = (cs + 159) / 160 * 160;
        Matrix check(rs, gap + xy.rows());
        for (int i = 0; i < rs; i++) {
          copy_n(T.a[i].begin(), cs, check.a[i].begin());
          copy_n(T.a[i].begin() + pad, xy.rows(), check.a[i].begin() + gap);
        }
        auto piv = check.rank();
        int gain =
            count_if(piv.begin(), piv.end(), [&](auto v) { return v >= gap; });
        out << "symmetric " << cs << " rows " << rs << " rank "
            << piv.size() - gain << " extra " << gain << endl;
      }
      cerr << "end " << g << " " << cursor << " of " << count << " " << timer()
           << endl;
    }
    assert(cursor == count);
    auto piv = T.rank();
    int plain = 0, side = 0;
    for (int v : piv) {
      assert(v < cols || v >= pad);
      plain += v < cols;
      side += v >= pad;
    }
    out << "basis " << cols << " rank " << plain << " appended " << xy.rows()
        << " joint " << piv.size() << " gain " << side << endl;
  }
};

void project_three(Stream &all_u, const Matrix &alternating, ostream &out,
                   bool all) {
  int gain = intersect(all_u, alternating);
  assert(gain == 3 && all_u.K.rows() == 40);
  Projection test;
  test.run(all_u, 5, out, all);
}
