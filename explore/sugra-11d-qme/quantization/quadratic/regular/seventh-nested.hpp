// First reduce within fixed (L,-p,b,multiset of form second indices).
// Retain the compressed minors for solving with arbitrary right hand sides.
struct Region {
  int lo, hi;
  V spare;
  Border sub[2];
  int end(vector<Cell> const &c, int s) const { return c[hi].offset[s] + c[hi].size[s]; }
};
vector<Region> blocks;
struct SolveWork {
  vector<Tiny> x, rhs, force;
  Tiny done, empty;
  vector<Batch> stack;
  int n, mid;
  Packed const &aux;
  SolveWork(int m, int a, Packed const &g)
      : x(m + g.size()), rhs(a), done(g.size()), n(0), mid(m), aux(g) {}
  void resize(int width) {
    if (n != width) {
      n = width;
      stack.assign(64, Batch(n));
    }
  }
  Tiny const &value(int i, int depth, bool local) {
    if (i < mid)
      return x[i];
    if (local)
      return empty;
    int a = i - mid;
    if (done[a] == 2)
      return x[i];
    ck(!done[a] && depth < 64);
    done[a] = 1;
    auto &b = stack[depth];
    for (auto e : aux[a])
      b.add(e.a, value(e.i, depth + 1, false));
    b.emit(x[i]);
    done[a] = 2;
    return x[i];
  }
};
void solveSteps(int u, Region const &r, SolveWork &w, bool local) {
  Batch b(w.n);
  for (int h = u ? r.lo : r.hi; h >= r.lo && h <= r.hi; h += u ? 1 : -1) {
    auto &c = cells[h];
    auto &steps = c.steps[u];
    bool live = !c.free.empty();
    for (auto &t : steps) {
      for (auto e : all[u][t.j])
        if (int(e.i) >= N[1] || levels[1][e.i] != h)
          b.add(e.a, w.value(e.i, 0, local));
      if (!w.force.empty())
        b.add(1, w.force[t.j]);
      for (auto e : t.lower)
        b.add(e.a, w.rhs[e.i]);
      b.emit(w.rhs[t.j]);
      if (!w.rhs[t.j].empty())
        live = true;
    }
    if (!live)
      continue;
    for (auto i = steps.rbegin(); i != steps.rend(); ++i) {
      auto &t = *i;
      b.add(1, w.rhs[t.j]);
      for (auto e : t.upper)
        b.add(e.a, w.x[e.i]);
      b.emit(w.x[t.i], t.scale);
    }
    for (auto &t : steps)
      Tiny{}.swap(w.rhs[t.j]);
  }
}
// Fixed combinations of endpoint columns. When order is specified evaluate
// only the selected combinations of the inner reduction.
bool project(int u, int first, int past, SolveWork &w, bool local, int rows, V const *order,
             int output, Wide &out, uint64_t seed) {
  int n = w.n;
  out.assign(int64_t(output) * n, 0);
  Batch b(n);
  V times(output);
  auto rnd = [&]() {
    seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
    return uint32_t(seed >> 32);
  };
  for (int j = first; j < past; j++) {
    int i[5], c[5];
    bool live = false;
    for (int k = 0; k < 5; k++) {
      int p = rnd() % rows;
      i[k] = order ? (*order)[p] : p;
      c[k] = 1 + rnd() % (P - 1);
      live |= i[k] >= 0;
    }
    if (!live)
      continue;
    for (auto e : all[u][j])
      b.add(e.a, w.value(e.i, 0, local));
    if (!w.force.empty())
      b.add(1, w.force[j]);
    if (!b.finish())
      continue;
    ck(!chosen[u][j]);
    for (int k = 0; k < 5; k++)
      if (i[k] >= 0) {
        auto a = out.data() + int64_t(i[k]) * n;
        if (times[i[k]]++ == 32000) {
          for (int h = 0; h < n; h++)
            a[h] %= P;
          times[i[k]] = 1;
        }
        for (int h = 0; h < n; h++)
          a[h] += c[k] * b.buf[h];
      }
  }
  unsigned mask = 0;
  for (auto &a : out) {
    a %= P;
    mask |= a;
  }
  return mask != 0;
}
static constexpr uint64_t localSeed = 1477360911u;
void localRank(int u, Region &r, SolveWork &w, Tiny &used, int width) {
  V available;
  for (auto i : r.spare)
    if (!shortRows || !used[i])
      available.push_back(i);
  int m = available.size();
  if (!m)
    return;
  int rows = m + 64;
  Tiny a(int64_t(m) * rows);
  Wide tmp;
  for (int i = 0; i < m; i += width) {
    int n = min(width, m - i);
    w.resize(n);
    for (int j = 0; j < n; j++) {
      auto &t = w.x[available[i + j]];
      ck(t.empty());
      t.resize(n);
      t[j] = 1;
    }
    solveSteps(u, r, w, true);
    project(u, cells[r.lo].offset[2 * u], r.end(cells, 2 * u), w, true, rows, nullptr, rows,
            tmp, localSeed);
    for (int j = 0; j < rows; j++)
      for (int l = 0; l < n; l++)
        a[int64_t(j) * m + i + l] = tmp[j * n + l];
    for (int j = cells[r.lo].offset[1]; j < r.end(cells, 1); j++)
      Tiny{}.swap(w.x[j]);
  }
  auto &z = r.sub[u];
  z.reduce(a, rows, m, available, used);
  auto &c = cells[r.lo];
  counts[c.L][u + 1] += z.k;
  cell(c)[u + 1] += z.k;
  if (m > 750)
    cerr << "inner " << u << " " << c.L << " " << c.p << " " << c.b << " " << c.gp << " " << m
         << " " << z.k << " " << peak() << " " << elapsed() << endl;
  ck(peak() < 2540);
}
void prepareBlocks(int width) {
  int largest = 0;
  for (int i = 0; i < int(cells.size()); i++) {
    if (!i || cells[i - 1].gp != cells[i].gp ||
        (blockLimit > 0 && !blocks.back().spare.empty() &&
         int(blocks.back().spare.size() + cells[i].free.size()) > blockLimit))
      blocks.push_back(Region{i, i, {}, {}});
    auto &r = blocks.back();
    r.hi = i;
    auto &c = cells[i];
    r.spare.insert(r.spare.end(), c.free.begin(), c.free.end());
    largest = max(largest, int(r.spare.size()));
  }
  int gid = 0;
  for (auto &r : blocks) {
    for (int i = r.lo; i <= r.hi; i++)
      cells[i].gp = gid;
    gid++;
  }
  cerr << "groups " << blocks.size() << " largest " << largest << " peak " << peak() << endl;
  ck(largest < 24000);
  Tiny used(N[1]);
  for (int u = 0; u < 2; u++)
    if (want(u)) {
      SolveWork w(N[1], N[2 * u], aux[u]);
      for (auto &r : blocks)
        localRank(u, r, w, used, width);
    }
  int sum[2] = {0, 0};
  for (auto &r : blocks)
    for (int u = 0; u < 2; u++)
      sum[u] += r.sub[u].k;
  auto old = free.size();
  free.erase(remove_if(free.begin(), free.end(), [&](int i) { return used[i]; }), free.end());
  ck(old == free.size() + sum[0] + sum[1]);
  cout << "nested " << sum[0] << " " << sum[1] << " remain " << free.size() << endl;
}
void solveRegion(int u, Region &r, SolveWork &w) {
  solveSteps(u, r, w, false);
  auto &z = r.sub[u];
  int m = z.k, n = w.n;
  if (!m)
    return;
  Wide v;
  auto compressed = [&]() {
    return project(u, cells[r.lo].offset[2 * u], r.end(cells, 2 * u), w, false,
                   z.order.size(), &z.order, m, v, localSeed);
  };
  if (!compressed())
    return;
  z.solve(v, n);
  for (int i = 0; i < m; i++) {
    auto &t = w.x[z.pos[i]];
    ck(t.empty());
    int mask = 0;
    auto q = v.data() + int64_t(i) * n;
    for (int j = 0; j < n; j++)
      mask |= q[j];
    if (mask) {
      t.resize(n);
      for (int j = 0; j < n; j++)
        t[j] = (P - q[j]) % P;
    }
  }
  for (int h = r.lo; h <= r.hi; h++)
    for (auto &s : cells[h].steps[u])
      Tiny{}.swap(w.x[s.i]);
  solveSteps(u, r, w, false);
  ck(!compressed());
}
int nestedGain(int u, int width) {
  int m = free.size();
  if (!m)
    return 0;
  ck(m < 27500);
  int rows = m + 64;
  Tiny matrix(int64_t(rows) * m);
  for (int i = 0; i < m; i += width) {
    int n = min(m - i, width);
    SolveWork w(N[1], N[2 * u], aux[u]);
    w.resize(n);
    for (int j = 0; j < n; j++) {
      auto &t = w.x[free[i + j]];
      t.resize(n);
      t[j] = 1;
    }
    int low = cells[levels[1][free[i]]].gp, high = cells[levels[1][free[i + n - 1]]].gp;
    for (int a = u ? 0 : int(blocks.size()) - 1; a >= 0 && a < int(blocks.size());
         a += u ? 1 : -1) {
      auto &r = blocks[a];
      int gp = cells[r.lo].gp;
      if (u ? gp >= low : gp <= high)
        solveRegion(u, r, w);
    }
    Wide tmp;
    project(u, 0, N[2 * u], w, false, rows, nullptr, rows, tmp, 152238727u);
    for (int j = 0; j < rows; j++)
      for (int l = 0; l < n; l++)
        matrix[int64_t(j) * m + (u ? m - 1 - i - l : i + l)] = tmp[j * n + l];
    cerr << "outer " << u << " " << i << " " << m << " " << peak() << " " << elapsed()
         << endl;
    ck(peak() < 2500);
  }
  auto cols = outerPivots(matrix, rows, m);
  for (int j : cols) {
    auto &c = cells[levels[1][free[u ? m - 1 - j : j]]];
    counts[c.L][u + 1]++;
    cell(c)[u + 1]++;
  }
  return int(cols.size());
}
