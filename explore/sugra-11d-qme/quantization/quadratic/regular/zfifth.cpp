#define REGULAR_LIBRARY
#include "regular.cpp"

// Construct candidate coefficients. The Python pass verifies each rational
// equation.
void candidate() {
  using IW = long long;
  int m, n, seed;
  ck(cin >> m >> n >> seed);
  ck(m == 34096 && n == 16576 && seed == 5735);
  vector<vector<pair<int, IW>>> data(m);
  Mat cols(m);
  V used(n);
  for (auto &x : used) {
    ck(cin >> x);
    ck(x == 0 || x == 1);
  }
  for (int j = 0; j < m; j++) {
    int l;
    ck(cin >> l);
    ck(l >= 0 && l <= n);
    while (l--) {
      int i;
      IW c;
      ck(cin >> i >> c);
      ck(0 <= i && i < n && abs(c) < 30000000000LL);
      if (used[i])
        continue;
      data[j].emplace_back(i, c);
      if (md(c))
        cols[j].emplace_back(i, md(c));
    }
  }
  Sparse s(cols, used);
  Solve h;
  h.links.resize(m);
  while (s.choice() != INT64_MAX)
    s.step(used, &h);
  ck(s.rank == 12315 && !used[seed]);

  // Fix the free coordinate, then lift the same triangular solve one digit at a
  // time.
  vector<IW> residue(m);
  for (int k = 0; k < 100; k++) {
    V r(m), z(n);
    if (!k)
      z[seed] = 1;
    for (int j = 0; j < m; j++)
      r[j] = md(-residue[j]);
    for (auto &x : h.history) {
      IW c = r[x.j];
      for (auto [j, v] : h.links[x.j])
        c += r[j] * v;
      r[x.j] = md(c);
    }
    for (auto it = h.history.rbegin(); it != h.history.rend(); it++) {
      IW v = r[it->j];
      int a = 0;
      for (auto [i, c] : it->col) {
        if (i == it->i)
          a = c;
        else
          v -= z[i] * c;
      }
      z[it->i] = md(v * inv(a));
    }
    for (int j = 0; j < m; j++) {
      IW c = residue[j];
      for (auto [i, v] : data[j])
        c += v * z[i];
      ck(!md(c));
      residue[j] = c / P;
    }
    for (auto a : z)
      cout << a << " ";
    cout << "\n";
  }
}
Pack functional(Transfer &t) {
  map<Word, int> indices;
  for (int i = 0; i < t.N[1]; i++)
    if (t.cells[t.levels[1][i]].radial < 10)
      ck(indices.emplace(t.basis[1][i], i).second);
  int c, p, n;
  Pack r;
  while (cin >> c >> p >> n) {
    Word w(1, p);
    while (n--) {
      int i;
      ck(cin >> i);
      w.push_back(i);
    }
    r.emplace_back(indices.at(w), c);
  }
  ck(cin.eof() && r.size() == 2942);
  return r;
}
int main(int argc, char **argv) {
  for (int i = 1; i < 96; i++)
    invs[i] = inv(i);
  ck(argc == 2);
  if (string(argv[1]) == "solve") {
    candidate();
    return 0;
  }
  bool joint = string(argv[1]) == "joint";
  variation_count = joint;
  radial_height = joint ? 3 : 2;
  Transfer t({7, 6, joint ? 1 : -3, -20, 30, 1, 40, 0, true}, joint ? -1 : 0);
  t.factor();
  auto f = functional(t);
  if (!joint)
    t.generate(0);
  t.generate(1);
  t.all[1].push_back(std::move(f));
  t.chosen[1].push_back(0);
  t.levels[2].push_back(t.cells.size());
  t.N[2]++;
  if (!joint) {
    V v(t.N[1]);
    for (auto e : t.all[1].back())
      v[e.i] = e.a;
    auto dot = [&](auto &&self, Pack const &g) -> int {
      int x = 0;
      for (auto e : g)
        x = md(x + e.a * (int(e.i) >= t.N[1]
                              ? self(self, t.aux[0][e.i - t.N[1]])
                              : v[e.i]));
      return x;
    };
    for (auto &g : t.all[0])
      ck(!dot(dot, g));
  }
  int u = joint ? 132273 : t.rc[0] + t.gain(0, 128);
  int v = t.rc[1] + t.gain(1, 128);
  cout << "ranks " << u << " " << v << " excess " << t.N[1] - u - v << endl;
  ck(u + v == t.N[1]);
}
