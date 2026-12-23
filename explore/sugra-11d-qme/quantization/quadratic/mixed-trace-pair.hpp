// All passive corrections with at most two higher factors.
namespace pair_rows {

int depth, upper;
using Pair = pair<int, int>;
vector<Pair> shifts;
void readall(const char *path) {
  ifstream h(path, ios::binary);
  auto read = [&]() {
    C i;
    h.read((char *)&i, 4);
    assert(h);
    return int(i);
  };
  depth = read();
  upper = read();
  int nt = read();
  assert(depth == (p == 251 ? 5 : 6) && upper == (p == 251 ? 26 : 27));
  assert(nt == (depth + 1) * (depth + 2) / 2);
  for (int i = 0; i < nt; i++) {
    int a = read(), b = read();
    assert(a >= 0 && b >= 0 && a + b <= depth);
    shifts.emplace_back(a, b);
  }
  for (auto &pts : points)
    for (auto &z : pts) {
      assert(read() == int(z.c) && read() == int(z.d));
      for (int n = 4; n <= upper; n++)
        for (auto [a, b] : shifts) {
          int m = n + a + 2 * b;
          if (m > upper)
            continue;
          assert(read() == n && read() == a && read() == b);
          auto &X = z.passive[n][a][b];
          X = M(phi[n].size(), V(phi[m].size()));
          for (auto &row : X)
            for (auto &v : row) {
              v = read();
              assert(v < p);
            }
          if (!a && !b)
            assert(X == z.f[n]);
        }
    }
}
struct Term {
  int which, a1, b1, a2, b2;
  C coeff;
};
struct Edge {
  Profile *t;
  vector<Term> terms;
};
C bin(int n, int k) {
  C v = 1;
  for (int j = 0; j < k; j++)
    v = prod(v, prod(n - j, inv(j + 1)));
  return v;
}
vector<Edge> related(Profile &x, vector<Profile> &all) {
  vector<Edge> out;
  for (auto &y : all) {
    if (y.d[0] < x.d[0] || y.d[1] < x.d[1] || y.L < x.L ||
        y.L > x.L + 2 * depth)
      continue;
    Edge e{&y, {}};
    // Both assignments of the two factors. For equal target degrees
    // divide by two to use the symmetric dual coordinates.
    for (int w = 0; w < 2; w++) {
      int d1 = int(y.d[w]) - int(x.d[0]), d2 = int(y.d[1 - w]) - int(x.d[1]);
      for (int j = 0; 2 * j <= x.s - y.s; j++) {
        int A = x.s - y.s - 2 * j, B = x.r - y.r + j;
        if (B < 0)
          continue;
        C c = prod(bin(x.r + j - 1, j), power(p - inv(4), j));
        if (y.d[0] == y.d[1])
          c = prod(c, inv(2));
        for (int b = 0; b <= B; b++) {
          int a1 = d1 - 2 * b, a2 = d2 - 2 * (B - b);
          if (a1 < 0 || a2 < 0)
            continue;
          assert(a1 + a2 == A && A + B + j == (y.L - x.L) / 2);
          e.terms.push_back({w, a1, b, a2, B - b, c});
        }
      }
    }
    if (!e.terms.empty())
      out.push_back(std::move(e));
  }
  return out;
}
// Keep only the occupied interval of each pivot row.
struct Rank {
  int m, rank = 0;
  M mat;
  Rank(int n) : m(n), mat(n) {}
  int add(vector<I> &row, int start) {
    for (int i = start; i < m; i++) {
      C x = row[i] % p;
      if (!x)
        continue;
      if (mat[i].empty()) {
        C u = inv(x);
        int end = m;
        while (end > i + 1 && row[end - 1] % p == 0)
          end--;
        auto &w = mat[i];
        w.resize(end - i);
        for (int j = i; j < end; j++)
          w[j - i] = prod(u, row[j] % p);
        rank++;
        return i;
      }
      const C *v = mat[i].data();
      for (int j = 1; j < int(mat[i].size()); j++)
        row[i + j] += I(p - x) * v[j];
    }
    return -1;
  }
};
void test(vector<Profile> &all, int extra) {
  assert(!all.empty());
  cout << "two jets, rotation pole " << all[0].u << "\n";
  sort(all.begin(), all.end(), [](auto &x, auto &y) {
    return tie(x.L, x.r, x.s, x.d) < tie(y.L, y.r, y.s, y.d);
  });
  int total = 0;
  for (auto &x : all) {
    V b;
    x.enumerate(b, x.L - 3);
    x.offset = total;
    total += x.bs.size();
  }
  assert(total < 12000);
  Rank rank(total);
  mt19937 gen(981175);
  int lastL = all.back().L;
  for (auto it = all.rbegin(); it != all.rend(); it++) {
    auto &x = *it;
    if (lastL != x.L) {
      cout << "finished " << lastL << " rank " << rank.rank << " gap "
           << total - rank.rank - x.offset - x.bs.size() << endl;
      lastL = x.L;
    }
    auto E = related(x, all);
    V W[2], B[2][7][7];
    for (int i = 0; i < 2; i++) {
      W[i].resize(phi[x.d[i]].size());
      for (auto [a, b] : shifts)
        if (x.d[i] + a + 2 * b <= C(upper))
          B[i][a][b].resize(phi[x.d[i] + a + 2 * b].size());
    }
    int v = x.r - x.s - 13;
    int q = max(0, (1 - v) / 2), a = v + 2 * q;
    int m = x.bs.size();
    for (int t = 0; t < m + extra && rank.rank < total - x.offset; t++) {
      auto &pts = points[gen() % points.size()];
      for (auto &w : W)
        for (auto &g : w)
          g = gen() % p;
      vector<I> row(total);
      for (auto &z : pts) {
        for (int i = 0; i < 2; i++)
          for (auto [a, b] : shifts) {
            auto &T = z.passive[x.d[i]][a][b];
            auto &f = B[i][a][b];
            for (int h = 0; h < int(f.size()); h++) {
              I s = 0;
              for (int l = 0; l < int(W[i].size()); l++)
                s += I(W[i][l]) * T[l][h];
              f[h] = s % p;
            }
          }
        C scale = prod(z.trace, prod(power(z.d, a), power(z.disc, q)));
        C cp[13], dp[13];
        cp[0] = dp[0] = 1;
        for (int j = 1; j <= 12; j++) {
          cp[j] = prod(cp[j - 1], z.c);
          dp[j] = prod(dp[j - 1], z.d);
        }
        for (auto &e : E) {
          auto &y = *e.t;
          for (int j = 0; j < int(y.bs.size()); j++) {
            auto &b = y.bs[j];
            C val = prod(scale, prod(cp[b.i], dp[b.j]));
            I cum = 0;
            for (auto [i, a1, b1, a2, b2, u] : e.terms)
              cum +=
                  I(u) * prod(B[0][a1][b1][b.h[i]], B[1][a2][b2][b.h[1 - i]]);
            row[y.offset + j] += prod(val, cum % p);
          }
        }
      }
      rank.add(row, x.offset);
    }
  }
  cout << "total " << total << " rank " << rank.rank << " gap "
       << total - rank.rank << endl;
  assert(total == rank.rank);
}
} // namespace pair_rows
void pair_test(const char *path) {
  pair_rows::readall(path);
  array<vector<Profile>, 3> pairs;
  map<int, array<int, 2>> singles;
  for (Profile x; cin >> x.k; x = Profile()) {
    assert(x.k == 1 || x.k == 2);
    x.d.resize(x.k);
    int excess = 0;
    for (auto &n : x.d) {
      cin >> n;
      assert(n >= 4 && n <= 28);
      excess += n - 3;
    }
    cin >> x.r >> x.s >> x.u >> x.L;
    assert(cin && is_sorted(x.d.begin(), x.d.end()));
    assert(x.r >= 1 && x.s >= 1 && (x.u == 1 || x.u == 2));
    assert(excess + 2 * x.r + x.s + 3 * x.u == 31);
    assert(x.L == 17 + 2 * (x.k - x.r - x.s - x.u) && x.L >= 3 && x.L <= 15);
    if (x.k == 1) {
      int r = x.calculate();
      assert(r == int(x.bs.size()));
      auto &b = singles[x.u];
      b[0]++;
      b[1] += r;
    } else {
      assert(x.d.back() <= 27);
      pairs[x.u].push_back(std::move(x));
    }
  }
  assert(cin.eof() && singles.size() == 2);
  for (auto &[u, b] : singles)
    cout << "one jet, rotation pole " << u << " profiles " << b[0]
         << " full rank " << b[1] << "\n";
  for (int u : {1, 2})
    pair_rows::test(pairs[u], 120);
}
