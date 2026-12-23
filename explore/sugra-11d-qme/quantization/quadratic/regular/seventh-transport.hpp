#include "seventh-kernel.hpp"
#include <cstdio>
struct Sheets {
  int columns, width;
  vector<unique_ptr<FILE, int (*)(FILE *)>> data;
  Sheets(int m, int w) : columns(m), width(w) {
    for (int i = 0; i < m; i += width) {
      data.emplace_back(tmpfile(), fclose);
      ck(data.back());
    }
  }
  int cap(int i) const { return min(columns - i, width); }
  FILE *at(int i) {
    ck(i % width == 0);
    return data.at(i / width).get();
  }
  void reset() {
    for (auto &f : data)
      rewind(f.get());
  }
  void read(int i, int n, Tiny &v) {
    ck(v.empty());
    int h = cap(i);
    v.resize(n);
    ck(n >= h && fread(v.data(), 1, h, at(i)) == size_t(h));
  }
  void write(int i, Tiny const &v) {
    int n = cap(i);
    ck(n == int(v.size()) && fwrite(v.data(), 1, n, at(i)) == size_t(n));
  }
  void save(int i, int a, int b, vector<Tiny> const &x) {
    Tiny z(cap(i));
    for (int j = a; j < b; j++)
      write(i, x[j].empty() ? z : x[j]);
  }
  // Apply the restriction to the kernel in row blocks, discarding zero coordinates.
  void convert(Sheets &out, Kernel const &k, Basis &words) {
    reset();
    ck(columns == k.m && k.surviving == out.columns);
    if (k.surviving == 0) {
      words.clear();
      return;
    }
    int h = k.surviving, kept = 0;
    V selected;
    vector<int> plain;
    for (int i = 0; i < columns; i++)
      if (k.pivot[i] >= 0)
        selected.push_back(i);
      else
        plain.push_back(i);
    int pend = selected.size();
    vector<double> b(pend * h);
    for (int i = 0; i < pend; i++)
      for (int j = 0; j < h; j++)
        b[i * h + j] = k.basis[selected[i]][j];
    constexpr int bs = 768;
    vector<double> a(bs * 192), c(bs * h);
    Wide buf(bs * h);
    Tiny x(bs * columns), t(width);
    for (int low = 0; low < int(words.size()); low += bs) {
      int cnt = min(bs, int(words.size()) - low);
      for (int i = 0; i < columns; i += width) {
        auto f = at(i);
        int n = cap(i);
        for (int j = 0; j < cnt; j++)
          ck(fread(x.data() + j * columns + i, 1, n, f) == size_t(n));
      }
      for (int j = 0; j < cnt; j++)
        for (int i = 0; i < h; i++)
          buf[j * h + i] = x[j * columns + plain[i]];
      for (int i = 0; i < pend; i += 192) {
        int q = min(192, pend - i), mask = 0;
        for (int j = 0; j < cnt; j++)
          for (int u = 0; u < q; u++) {
            int v = x[j * columns + selected[i + u]];
            mask |= v;
            a[j * q + u] = v;
          }
        if (!mask)
          continue;
        mixed_panel::product(cnt, h, q, a.data(), q, b.data() + i * h, c.data());
        for (int j = 0; j < cnt * h; j++)
          buf[j] += int(c[j]);
      }
      for (int j = 0; j < cnt; j++) {
        unsigned mask = 0;
        for (int i = 0; i < h; i++) {
          auto &e = buf[j * h + i];
          e %= P;
          mask |= e;
        }
        if (!mask)
          continue;
        if (kept != low + j)
          words[kept] = std::move(words[low + j]);
        kept++;
        for (int i = 0; i < h; i += width) {
          int n = out.cap(i);
          t.resize(n);
          for (int g = 0; g < n; g++)
            t[g] = buf[j * h + i + g];
          out.write(i, t);
        }
      }
    }
    words.resize(kept);
    out.reset();
  }
};
// Only terminal words with a nonzero value in the carried kernel are
// present when transferring incoming rank. Delete branches missing all
// such words. A node with one successor becomes a scaled edge.
static void prune(Transfer &jump) {
  auto &aux = jump.aux[0];
  int n = jump.N[1];
  vector<Entry> alias(aux.size(), Entry(0, 0));
  Tiny mark(aux.size());
  Packed fresh;
  auto visit = [&](auto &&self, Pack &col, int depth) -> void {
    ck(depth < 64);
    int k = 0;
    for (auto e : col) {
      if (int(e.i) >= n) {
        int i = e.i - n;
        ck(i < int(aux.size()) && mark[i] != 1);
        if (!mark[i]) {
          mark[i] = 1;
          auto &q = aux[i];
          self(self, q, depth + 1);
          if (q.size() == 1)
            alias[i] = q[0];
          else if (!q.empty()) {
            alias[i] = Entry(n + int(fresh.size()), 1);
            fresh.push_back(std::move(q));
          }
          Pack{}.swap(q);
          mark[i] = 2;
        }
        auto a = alias[i];
        if (!a.a)
          continue;
        e = Entry(a.i, md(a.a * e.a));
      }
      col[k++] = e;
    }
    col.resize(k, Entry(0, 0));
    if (k > 1) {
      sort(col.begin(), col.end(), [](Entry a, Entry b) { return a.i < b.i; });
      int h = 0;
      for (int i = 0; i < k;) {
        int j = i + 1, v = col[i].a;
        while (j < k && col[i].i == col[j].i)
          v = md(v + col[j++].a);
        if (v)
          col[h++] = Entry(col[i].i, v);
        i = j;
      }
      col.resize(h, Entry(0, 0));
    }
    if (col.size() * 2 < col.capacity())
      col.shrink_to_fit();
  };
  for (auto &c : jump.all[0])
    visit(visit, c, 0);
  cerr << "retained " << fresh.size() << " of " << aux.size() << " " << peak() << " "
       << elapsed() << endl;
  aux.swap(fresh);
}

struct Transport {
  Basis active;
  Sheets state;
  int step, u, last, limit;
  V labels;
  map<int, array<int, 3>> counts;
  Transport(int w, int side, int high, int blockLimit)
      : state(0, w), step(w), u(side < 0), last(high), limit(blockLimit) {}
  // Outgoing: previously retained middle words -> current endpoints.
  // Incoming: current endpoints -> previously retained middle words.
  // Either orientation evaluates one rectangular block on the carried basis.
  void links(Transfer &jump, Seventh &z) {
    if (active.empty())
      return;
    jump.rf = z.rf;
    if (!u)
      jump.rf.hi = last;
    jump.landing = true;
    jump.basis[1].swap(active);
    jump.basis[2 * u].swap(z.basis[2 * u]);
    for (int i : {1, 2 * u}) {
      jump.N[i] = jump.basis[i].size();
      jump.levels[i].assign(jump.N[i], 0);
      ck(jump.N[i] < (1 << 24));
    }
    jump.cells.emplace_back();
    jump.cells[0].radial = 0;
    jump.all[u].resize(jump.N[2 * u]);
    jump.generate(u);
    jump.basis[1].swap(active);
    Basis{}.swap(jump.basis[2 * u]);
    if (!u)
      prune(jump);
    cerr << "linked " << jump.N[1] << " " << jump.N[2 * u] << " " << peak() << " "
         << elapsed() << endl;
  }
  void push(int i, int n, Seventh::SolveWork &w, Transfer &jump, Sheets &raw) {
    if (i >= state.columns || active.empty()) {
      Tiny zero(n);
      for (size_t j = 0; j < active.size(); j++)
        raw.write(i, zero);
      return;
    }
    Seventh::SolveWork v(active.size(), 0, jump.aux[u]);
    v.resize(n);
    for (int j = 0; j < int(active.size()); j++) {
      auto &row = v.x[j];
      state.read(i, n, row);
      raw.write(i, row);
      if (all_of(row.begin(), row.end(), [](Byte z) { return !z; }))
        Tiny{}.swap(row);
    }
    w.force.resize(jump.N[2 * u]);
    Batch b(n);
    for (int j = 0; j < jump.N[2 * u]; j++) {
      for (auto e : jump.all[u][j])
        b.add(e.a, v.value(e.i, 0, false));
      b.emit(w.force[j]);
    }
  }
  void run(Profile p, int width, int64_t cap) {
    Seventh z(p, 0, 1, cap, 0, 1, 1, 0, 20);
    z.shortRows = true;
    z.blockLimit = limit;
    z.factorWith(
        [&](Basis const &a, Basis const &b, Profile r) { return z.diagonal(a, b, r); }, cap);
    if (z.cells.empty() && u)
      return;
    for (int u = 0; u < 2; u++) {
      z.all[u].resize(z.N[2 * u]);
      z.generate(u);
    }
    z.probes();
    Basis{}.swap(z.basis[2 - 2 * u]);
    z.prepareBlocks(width);
    z.prepareLengths(width);
    if (z.lengths.empty()) {
      ck(!z.N[0] && !z.N[1] && !z.N[2]);
      return;
    }
    ck(z.lengths.size() == 1);
    counts[p.lo] = z.counts[p.lo];
    int old = labels.size(), m = old + z.free.size();
    cout << "before " << p.lo << " " << old << " " << z.free.size() << " " << active.size()
         << endl;
    if (!m)
      return;
    ck(m < 2400);
    Packed{}.swap(z.all[1 - u]);
    Packed{}.swap(z.aux[1 - u]);
    for (auto &c : z.cells)
      vector<Step>{}.swap(c.steps[1 - u]);
    for (auto &r : z.blocks)
      r.sub[1 - u] = Border();
    Sheets raw(m, step);
    int rows = m + 64;
    Wide res(int64_t(rows) * m);
    {
      Transfer jump;
      links(jump, z);
      Basis{}.swap(z.basis[2 * u]);
      for (int i = 0; i < m; i += step) {
        int n = raw.cap(i);
        Seventh::SolveWork w(z.N[1], z.N[2 * u], z.aux[u]);
        w.resize(n);
        push(i, n, w, jump, raw);
        for (int j = max(i, old); j < i + n; j++) {
          auto &v = w.x[z.free[j - old]];
          v.resize(n);
          v[j - i] = 1;
          labels.push_back(p.lo);
        }
        z.solveLength(u, z.lengths[0], w);
        Wide a;
        z.project(u, 0, z.N[2 * u], w, false, rows, nullptr, rows, a, 970343897u);
        for (int j = 0; j < rows; j++)
          copy_n(a.data() + j * n, n, res.data() + j * m + i);
        raw.save(i, 0, z.N[1], w.x);
        cerr << "batch " << p.lo << " " << i << " " << m << " " << peak() << " " << elapsed()
             << endl;
        ck(peak() < 2750);
      }
    }
    Kernel k(res, m, rows, labels);
    for (int j = 0; j < m; j++)
      if (k.pivot[j] >= 0)
        counts[labels[j]][1 + u]++;
    active.reserve(active.size() + z.N[1]);
    for (auto &v : z.basis[1])
      active.push_back(std::move(v));
    state = Sheets(k.surviving, step);
    raw.convert(state, k, active);
    labels = k.labels;
    cout << "carried " << p.lo << " " << m << " " << m - k.surviving << " " << labels.size()
         << " " << active.size() << endl;
    cerr << "done " << p.lo << " " << peak() << " " << elapsed() << endl;
  }
  void result() const {
    for (auto &[l, v] : counts) {
      int rest = v[0] - v[1] - v[2];
      ck(rest == count(labels.begin(), labels.end(), l));
      cout << "level " << l << " " << v[0] << " " << v[1] << " " << v[2] << " " << rest
           << endl;
    }
  }
};
int main(int argc, char **argv) {
  ck(argc >= 8 && argc <= 11);
  int lo = stoi(argv[4]), hi = stoi(argv[5]);
  int width = stoi(argv[6]), cap = stoi(argv[7]), step = argc >= 9 ? stoi(argv[8]) : width;
  int side = argc >= 10 ? stoi(argv[9]) : (argc == 8 ? 1 : -1),
      limit = argc >= 11 ? stoi(argv[10]) : (side == 1 ? 0 : 7500);
  ck(lo <= hi && width >= 1 && width <= 512 && step >= 1 && step <= 512 && abs(side) == 1 &&
     limit >= 0);
  for (int j = 1; j < 96; j++)
    invs[j] = inv(j);
  Transport f(step, side, hi, limit);
  for (int l = side == 1 ? hi : lo; lo <= l && l <= hi; l -= side) {
    Profile r{stoi(argv[1]), stoi(argv[2]), stoi(argv[3]), l, l, 1, 40, 0, true};
    f.run(r, width, cap);
    f.result();
  }
}
