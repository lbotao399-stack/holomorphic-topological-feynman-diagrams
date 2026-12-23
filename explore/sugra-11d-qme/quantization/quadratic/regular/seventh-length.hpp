// At a signed length, eliminate an additional square minor in the
// projected matrix obtained from the smaller block solutions.
static constexpr uint64_t lengthSeed = 152238727u;
vector<Region> lengths;
void clearAux(SolveWork &w) {
  for (int a = 0; a < int(w.done.size()); a++)
    if (w.done[a]) {
      w.done[a] = 0;
      Tiny{}.swap(w.x[N[1] + a]);
    }
}
void runLength(int u, Region &r, SolveWork &w, int low, int high) {
  for (int h = u ? low : high; h >= low && h <= high; h += u ? 1 : -1) {
    ck(blocks[h].lo >= r.lo && blocks[h].hi <= r.hi);
    solveRegion(u, blocks[h], w);
  }
}
void lengthRank(int u, Region &r, SolveWork &w, Tiny &used, int width) {
  V available;
  for (auto i : r.spare)
    if (!used[i])
      available.push_back(i);
  int m = available.size();
  if (!m)
    return;
  // The pole substitutions can stay inside a single signed length. Evaluate
  // them here and clear the auxiliary cache whenever their data change.
  ck(m < 24000);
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
    int low = u ? cells[levels[1][available[i]]].gp : cells[r.lo].gp;
    int high = u ? cells[r.hi].gp : cells[levels[1][available[i + n - 1]]].gp;
    runLength(u, r, w, low, high);
    project(u, cells[r.lo].offset[2 * u], r.end(cells, 2 * u), w, false, rows, nullptr, rows,
            tmp, lengthSeed);
    for (int j = 0; j < rows; j++)
      for (int l = 0; l < n; l++)
        a[int64_t(j) * m + i + l] = tmp[j * n + l];
    for (int j = cells[r.lo].offset[1]; j < r.end(cells, 1); j++)
      Tiny{}.swap(w.x[j]);
    clearAux(w);
    cerr << "band " << u << " " << cells[r.lo].L << " " << i << " " << m << " " << peak()
         << " " << elapsed() << endl;
    ck(peak() < 2450);
  }
  auto &z = r.sub[u];
  z.reduce(a, rows, m, available, used);
  auto &c = cells[r.lo];
  counts[c.L][u + 1] += z.k;
  cerr << "signed " << u << " " << c.L << " " << m << " " << z.k << " " << peak() << " "
       << elapsed() << endl;
}
void prepareLengths(int width) {
  for (int h = 0; h < int(cells.size()); h++) {
    if (!h || cells[h - 1].L != cells[h].L)
      lengths.push_back(Region{h, h, {}, {}});
    lengths.back().hi = h;
  }
  int z = 0;
  for (int i : free) {
    while (lengths[z].hi < levels[1][i])
      z++;
    lengths[z].spare.push_back(i);
  }
  Tiny used(N[1]);
  for (int u = 0; u < 2; u++) {
    SolveWork w(N[1], N[2 * u], aux[u]);
    for (auto &r : lengths)
      lengthRank(u, r, w, used, width);
  }
  int sum[2] = {};
  for (auto &r : lengths)
    for (int u = 0; u < 2; u++)
      sum[u] += r.sub[u].k;
  int old = free.size();
  free.erase(remove_if(free.begin(), free.end(), [&](int i) { return used[i]; }), free.end());
  ck(old == int(free.size()) + sum[0] + sum[1]);
  cout << "signed " << sum[0] << " " << sum[1] << " remain " << free.size() << endl;
}
void solveLength(int u, Region &r, SolveWork &w) {
  int low = cells[r.lo].gp, high = cells[r.hi].gp;
  runLength(u, r, w, low, high);
  // Apply the saved residual minor to the nonhomogeneous right hand
  // side. Only the previously unpaired coordinates receive new values.
  auto &z = r.sub[u];
  int m = z.k, n = w.n;
  if (!m)
    return;
  Wide v;
  auto compressed = [&]() {
    return project(u, cells[r.lo].offset[2 * u], r.end(cells, 2 * u), w, false,
                   z.order.size(), &z.order, m, v, lengthSeed);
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
  // Resolve the two lower triangular systems with these values fixed.
  for (int h = r.lo; h <= r.hi; h++)
    for (auto &s : cells[h].steps[u])
      Tiny{}.swap(w.x[s.i]);
  for (int g = low; g <= high; g++)
    for (int i : blocks[g].sub[u].pos)
      Tiny{}.swap(w.x[i]);
  clearAux(w);
  runLength(u, r, w, low, high);
  ck(!compressed());
}
int lengthGain(int u, int width) {
  int m = free.size();
  if (!m)
    return 0;
  ck(m < 24000);
  int rows = m + 64;
  Tiny matrix(int64_t(rows) * m);
  for (int i = 0; i < m; i += width) {
    int n = min(width, m - i);
    SolveWork w(N[1], N[2 * u], aux[u]);
    w.resize(n);
    for (int j = 0; j < n; j++) {
      auto &t = w.x[free[i + j]];
      t.resize(n);
      t[j] = 1;
    }
    int low = cells[levels[1][free[i]]].L, high = cells[levels[1][free[i + n - 1]]].L;
    for (int a = u ? 0 : int(lengths.size()) - 1; a >= 0 && a < int(lengths.size());
         a += u ? 1 : -1) {
      auto &r = lengths[a];
      int l = cells[r.lo].L;
      if (u ? l >= low : l <= high)
        solveLength(u, r, w);
    }
    Wide tmp;
    project(u, 0, N[2 * u], w, false, rows, nullptr, rows, tmp, 970343897u);
    for (int j = 0; j < rows; j++)
      for (int l = 0; l < n; l++)
        matrix[int64_t(j) * m + (u ? m - 1 - i - l : i + l)] = tmp[j * n + l];
    cerr << "joint " << u << " " << i << " " << m << " " << peak() << " " << elapsed()
         << endl;
    ck(peak() < 2450);
  }
  auto cols = outerPivots(matrix, rows, m);
  for (int j : cols)
    counts[cells[levels[1][free[u ? m - 1 - j : j]]].L][u + 1]++;
  return int(cols.size());
}
