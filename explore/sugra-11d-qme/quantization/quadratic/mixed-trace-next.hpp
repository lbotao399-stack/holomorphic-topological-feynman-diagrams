
// First transition on the profiles left by the invariant trace.
// Key = (rotation, linear, Hessian pole orders, sorted jet degrees).
using Key = tuple<int, int, int, V>;
using Group = pair<int, int>;
map<Key, Profile> targets;
struct Transition {
  Profile *t;
  int n, e, pos;
  C mult;
};
map<Key, vector<Transition>> incoming;
struct BasisMod {
  int m, rank = 0;
  M mat;
  BasisMod(int n) : m(n), mat(n) {}
  bool add(vector<I> &row) {
    for (int i = 0; i < m; i++) {
      C x = row[i] % p;
      if (!x)
        continue;
      if (mat[i].empty()) {
        C u = inv(x);
        mat[i].resize(row.size());
        for (int j = i; j < int(row.size()); j++)
          mat[i][j] = prod(u, row[j] % p);
        rank++;
        return true;
      }
      const C *v = mat[i].data();
      for (int j = i + 1; j < int(row.size()); j++)
        row[j] += I(p - x) * v[j];
    }
    return false;
  }
};
map<Group, BasisMod> glob;
void solve(Key key, vector<Transition> &morphisms) {
  auto &[u, r, s, d] = key;
  int k = d.size();
  auto &G = glob.at({u, k});
  if (G.rank == G.m)
    return;
  Profile x{k, r, s, u, 9, d, {}, {}, 0};
  V b;
  x.enumerate(b, 6);
  // Use the entire preceding support block so only rows in the
  // kernel of the preceding trace can contribute new boundaries.
  int pre = x.bs.size(), m = pre;
  for (auto &[t, n, e, pos, mult] : morphisms) {
    pos = m;
    m += t->dual.front().size();
    // e=0 differentiates the f pole. For e=1,2 one jet changes degree.
    if (!e)
      mult = p - prod(r, inv(4));
    else
      mult = prod(count(d.begin(), d.end(), n),
                  inv(count(d.begin(), d.end(), n + e) + 1));
  }
  int v = r - s - 11 - k;
  int q = max(0, (1 - v) / 2), a = v + 2 * q;
  assert(a >= 0 && q >= 0);
  array<V, 19> weights;
  array<array<V, 3>, 19> coeff;
  for (C n : d) {
    weights[n].resize(phi[n].size());
    for (int e = 0; e <= 2 && n + e <= 18; e++)
      coeff[n][e].resize(phi[n + e].size());
  }
  assert(m < 2000 && G.m < 3000);
  mt19937 gen(981175);
  BasisMod local(pre);
  BasisMod small(m - pre);
  for (int rep = 0;
       rep < m + max(15, m / 8) && small.rank < m - pre && G.rank < G.m;
       rep++) {
    auto &pts = points[gen() % points.size()];
    for (int i = 0; i < k; i++)
      if (!i || d[i] != d[i - 1])
        for (auto &v : weights[d[i]])
          v = gen() % p;
    vector<I> row(m);
    for (auto &z : pts) {
      for (int i = 0; i < k; i++)
        if (!i || d[i] != d[i - 1]) {
          int n = d[i];
          for (int e = 0; e <= 2 && n + e <= 18; e++)
            for (int h = 0; h < int(phi[n + e].size()); h++) {
              I x = 0;
              for (int l = 0; l < int(phi[n].size()); l++)
                x += I(weights[n][l]) * z.delta[n][e][l][h];
              coeff[n][e][h] = x % p;
            }
        }
      C E = prod(z.trace, prod(power(z.d, a), power(z.disc, q)));
      array<C, 9> cp, dp;
      cp[0] = dp[0] = 1;
      for (int j = 1; j < 9; j++) {
        cp[j] = prod(cp[j - 1], z.c);
        dp[j] = prod(dp[j - 1], z.d);
      }
      for (int i = 0; i < pre; i++) {
        auto &b = x.bs[i];
        C val = prod(E, prod(cp[b.i], dp[b.j]));
        for (int l = 0; l < k; l++)
          val = prod(val, coeff[d[l]][0][b.h[l]]);
        row[i] += val;
      }
      // Evaluate the first variation on the quotient columns of each target.
      for (auto &[t, n, e, pos, mult] : morphisms) {
        C base = prod(mult, E);
        int dim = t->dual.front().size();
        auto &a = t->d;
        for (int i = 0; i < int(t->bs.size()); i++) {
          auto &b = t->bs[i];
          C val = prod(base, prod(cp[b.i], dp[b.j])), partial = 0;
          if (!e)
            for (int l = 0; l < k; l++)
              val = prod(val, coeff[a[l]][0][b.h[l]]);
          else {
            for (int l = 0; l < k; l++) {
              C v = weights[a[l]].empty() ? 0 : coeff[a[l]][0][b.h[l]];
              partial = prod(partial, v);
              if (a[l] == C(n + e))
                partial = (partial + prod(val, coeff[n][e][b.h[l]])) % p;
              val = prod(val, v);
            }
            val = partial;
          }
          auto &dual = t->dual[i];
          for (int j = 0; j < dim; j++)
            row[pos + j] += I(val) * dual[j];
        }
      }
    }
    // Eliminate first against the source. Independent residual rows
    // are then embedded into the shared (u,k) quotient.
    if (local.add(row))
      continue;
    vector<I> tail(row.begin() + pre, row.end());
    if (!small.add(tail))
      continue;
    vector<I> whole(G.m);
    for (auto &[t, n, e, pos, mult] : morphisms) {
      for (int i = 0; i < int(t->dual.front().size()); i++)
        whole[t->offset + i] = row[pos + i] % p;
    }
    G.add(whole);
  }
}
void first_transition(const char *path) {
  ifstream D(path);
  assert(D);
  for (auto &pts : points)
    for (auto &z : pts) {
      C c, d;
      D >> c >> d;
      assert(c == z.c && d == z.d);
      for (int n = 4; n <= 18; n++)
        for (int s = 0; s <= 2 && s + n <= 18; s++) {
          auto &X = z.delta[n][s];
          X = M(phi[n].size(), V(phi[n + s].size()));
          for (auto &row : X)
            for (auto &a : row) {
              D >> a;
              assert(D && a < p);
            }
          if (s == 0)
            assert(X == z.f[n]);
        }
    }
  map<Group, int> counts;
  for (auto &[key, x] : targets) {
    x.offset = counts[{x.u, x.k}];
    counts[{x.u, x.k}] += x.dual.front().size();
  }
  for (auto &[g, v] : counts)
    glob.emplace(g, v);
  for (auto &[key, x] : targets) {
    auto [u, r, s, a] = key;
    if (r > 1)
      incoming[{u, r - 1, s + 2, a}].push_back({&x, 0, 0, 0, 0});
    for (int i = 0; i < x.k; i++)
      if (!i || a[i] != a[i - 1])
        for (int e = 1; e <= 2; e++)
          if (a[i] >= C(4 + e)) {
            V b = a;
            b[i] -= e;
            sort(b.begin(), b.end());
            incoming[{u, r + e - 1, s + 2 - e, b}].push_back(
                {&x, int(a[i]) - e, e, 0, 0});
          }
  }
  cout << "preceding profiles " << incoming.size() << "\n";
  cout << "u k residual rank remaining\n";
  for (auto &[g, b] : glob) {
    for (auto &[k, v] : incoming)
      if (get<0>(k) == g.first && int(get<3>(k).size()) == g.second)
        solve(k, v);
    cout << g.first << " " << g.second << " " << b.m << " " << b.rank << " "
         << b.m - b.rank << "\n";
    assert(b.m == b.rank);
  }
}
