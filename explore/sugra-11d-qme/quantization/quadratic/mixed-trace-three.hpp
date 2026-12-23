
#include <set>
#if defined(__ARM_FEATURE_DOTPROD)
#include <arm_neon.h>
#endif
namespace triple_rows {
using pair_rows::bin;
using pair_rows::depth;
using pair_rows::shifts;
using pair_rows::upper;
struct Block : Profile {
  vector<vector<uint8_t>> projection;
  vector<int> labels;
};
struct Coordinate {
  int level, r, s;
  V n;
  Basis b;
};
vector<Coordinate> retained;
using Byte = uint8_t;
using Small = vector<Byte>;
using Matrix = vector<Small>;
C dot(const Byte *x, const Byte *y, int n) {
#if defined(__ARM_FEATURE_DOTPROD)
  uint32x4_t a = vdupq_n_u32(0);
  int i = 0;
  for (; i + 15 < n; i += 16)
    a = vdotq_u32(a, vld1q_u8(x + i), vld1q_u8(y + i));
  C v = vaddvq_u32(a);
#else
  C v = 0;
  int i = 0;
#endif
  for (; i < n; i++)
    v += C(x[i]) * y[i];
  return v;
}
void update(C *row, const Byte *v, int n, C x) {
  for (int j = 0; j < n; j++)
    row[j] += C(x) * v[j];
}
// Pivot from the last free column. Earlier retained profiles have priority.
struct Rank {
  int rank = 0;
  Matrix pivots;
  int size() const { return pivots.size(); }
  bool add(vector<C> &row) {
    assert(int(row.size()) == size());
    for (int i = size() - 1; i >= 0; i--) {
      C x = row[i] % p;
      if (!x)
        continue;
      auto &w = pivots[i];
      if (w.empty()) {
        w.resize(i + 1);
        C y = inv(x);
        for (int j = 0; j <= i; j++)
          w[j] = prod(y, row[j] % p);
        rank++;
        return true;
      }
      update(row.data(), w.data(), i, p - x);
    }
    return false;
  }
  void extend(int l) {
    pivots.resize(size() + l);
    assert(size() < 25000);
  }
};
struct Term {
  int w[3], a[3], b[3];
  C coeff;
};
struct Edge {
  Block *target;
  vector<Term> terms;
  vector<int> labels;
  vector<C> acc;
};
vector<Edge> related(Block &x, vector<Block> &all) {
  vector<Edge> out;
  for (auto &y : all) {
    if (y.projection.empty() && (&y != &x))
      continue;
    if (y.L < x.L || y.L > x.L + 2 * depth || y.s > x.s)
      continue;
    if (y.d[0] < x.d[0] || y.d[1] < x.d[1] || y.d[2] < x.d[2])
      continue;
    Edge e{&y, {}, {}, {}};
    // Symmetric dual columns average over equal target degrees.
    int W[3] = {0, 1, 2};
    C fac = 1;
    if (y.d[0] == y.d[2])
      fac = inv(6);
    else if (y.d[0] == y.d[1] || y.d[1] == y.d[2])
      fac = inv(2);
    do {
      int D[3];
      for (int i = 0; i < 3; i++)
        D[i] = int(y.d[W[i]]) - int(x.d[i]);
      if (*min_element(D, D + 3) < 0)
        continue;
      for (int j = 0; 2 * j <= x.s - y.s; j++) {
        int A = x.s - y.s - 2 * j, B = x.r - y.r + j;
        if (B < 0)
          continue;
        C c = prod(fac, prod(bin(x.r + j - 1, j), power(p - inv(4), j)));
        for (int b = 0; b <= B; b++)
          for (int t = 0; t <= B - b; t++) {
            int v = B - b - t;
            int a1 = D[0] - 2 * b, a2 = D[1] - 2 * t, a3 = D[2] - 2 * v;
            if (min({a1, a2, a3}) < 0)
              continue;
            assert(a1 + a2 + a3 == A && A + B + j == (y.L - x.L) / 2);
            e.terms.push_back({{W[0], W[1], W[2]}, {a1, a2, a3}, {b, t, v}, c});
          }
      }
    } while (next_permutation(W, W + 3));
    if (!e.terms.empty()) {
      e.acc.resize(y.bs.size());
      out.push_back(std::move(e));
    }
  }
  return out;
}
mt19937 gen(981175);
int eliminate(Block &x, vector<Block> &all, Rank &R, int extra,
              bool lastlevel) {
  auto E = related(x, all);
  int m = x.bs.size();
  // Each later profile carries its expression in the free columns of
  // its own and still later profiles. Collect only the labels used here.
  set<int> active;
  for (auto &e : E)
    for (auto i : e.target->labels)
      active.insert(i);
  x.labels = {active.begin(), active.end()};
  int f = x.labels.size();
  for (auto &e : E)
    if (e.target != &x)
      for (auto i : e.target->labels) {
        int j =
            lower_bound(x.labels.begin(), x.labels.end(), i) - x.labels.begin();
        assert(j < f && x.labels[j] == i);
        e.labels.push_back(j);
      }
  int v = x.r - x.s - 14;
  int q = max(0, (1 - v) / 2), a = v + 2 * q;
  V W[3], B[3][8][8];
  for (int i = 0; i < 3; i++) {
    W[i].resize(phi[x.d[i]].size());
    for (auto [a, b] : shifts)
      if (x.d[i] + a + 2 * b <= C(upper))
        B[i][a][b].resize(phi[x.d[i] + a + 2 * b].size());
  }
  Matrix piv(m);
  int rank = 0;
  int stalled = 0;
  vector<C> global(R.size());
  for (int rep = 0;
       rep < m + extra && stalled < 6 && (rank < m || R.rank < R.size());
       rep++) {
    int oldRank = rank + R.rank;
    auto &pts = points[gen() % points.size()];
    for (auto &w : W)
      for (auto &g : w)
        g = gen() % p;
    for (auto &e : E)
      fill(e.acc.begin(), e.acc.end(), 0);
    for (auto &z : pts) {
      for (int i = 0; i < 3; i++)
        for (auto [a, b] : shifts) {
          auto &T = z.passive[x.d[i]][a][b];
          auto &f = B[i][a][b];
          for (int h = 0; h < int(f.size()); h++) {
            C s = 0;
            for (int l = 0; l < int(W[i].size()); l++)
              s += C(W[i][l]) * T[l][h];
            f[h] = s % p;
          }
        }
      C scale = prod(z.trace, prod(power(z.d, a), power(z.disc, q)));
      C cp[15], dp[15];
      cp[0] = dp[0] = 1;
      for (int j = 1; j <= 14; j++) {
        cp[j] = prod(cp[j - 1], z.c);
        dp[j] = prod(dp[j - 1], z.d);
      }
      for (auto &e : E) {
        auto &y = *e.target;
        // For each retained triple of y powers, the other dual
        // columns only change the c,d monomial.
        C cum = 0;
        for (int j = 0; j < int(y.bs.size()); j++) {
          auto &b = y.bs[j];
          if (!b.j) {
            C tmp = 0;
            for (auto &t : e.terms) {
              C val = t.coeff;
              for (int i = 0; i < 3; i++)
                val *= B[i][t.a[i]][t.b[i]][b.h[t.w[i]]];
              tmp += val % p;
            }
            cum = prod(scale, tmp % p);
          }
          e.acc[j] += prod(cum, prod(cp[b.i], dp[b.j]));
        }
      }
    }
    // Project later coefficients and pivot the current profile first.
    V row(m + f);
    for (auto &e : E) {
      if (e.target == &x) {
        copy(e.acc.begin(), e.acc.end(), row.begin());
        continue;
      }
      Small z(e.acc.size());
      for (int i = 0; i < int(z.size()); i++)
        z[i] = e.acc[i] % p;
      auto &cols = e.target->projection;
      for (int i = 0; i < int(cols.size()); i++)
        row[m + e.labels[i]] += dot(z.data(), cols[i].data(), z.size()) % p;
    }
    bool used = false;
    for (int i = 0; i < m; i++) {
      C y = row[i] % p;
      if (!y)
        continue;
      auto &v = piv[i];
      if (v.empty()) {
        C c = inv(y);
        v.resize(m + f);
        for (int j = i; j < m + f; j++)
          v[j] = prod(c, row[j] % p);
        rank++;
        used = true;
        break;
      }
      update(row.data() + i + 1, v.data() + i + 1, m + f - i - 1, p - y);
    }
    if (!used && R.rank < R.size()) {
      fill(global.begin(), global.end(), 0);
      for (int i = 0; i < f; i++)
        global[x.labels[i]] = row[m + i] % p;
      R.add(global);
    }
    stalled = (oldRank == rank + R.rank ? stalled + 1 : 0);
  }
  int deficiency = m - rank;
  for (int i = 0; i < m; i++)
    if (piv[i].empty())
      retained.push_back({x.L, x.r, x.s, x.d, x.bs[i]});
  // Back substitution gives the projection onto free columns.

  if (!lastlevel) {
    for (int j = 0; j < deficiency; j++)
      x.labels.push_back(R.size() + j);
    R.extend(deficiency);
    vector<int> label(m, -1);
    int fi = f;
    for (int i = 0; i < m; i++)
      if (piv[i].empty())
        label[i] = fi++;
    assert(fi == int(x.labels.size()));
    x.projection.resize(fi, Small(m));
    for (int l = 0; l < fi; l++) {
      auto &col = x.projection[l];
      for (int i = m - 1; i >= 0; i--) {
        if (label[i] >= 0) {
          col[i] = label[i] == l;
          continue;
        }
        C v = dot(piv[i].data() + i + 1, col.data() + i + 1, m - i - 1);
        if (l < f)
          v += piv[i][m + l];
        col[i] = (p - v % p) % p;
      }
    }
  } else {
    x.labels.clear();
    R.extend(deficiency);
  }
  return deficiency;
}
// Put these simple-pole profiles first to reduce the number of
// different jet triples needed as representatives.
bool preferred(const V &d) {
  static const set<V> profiles = {
      {7, 11, 13}, {8, 11, 12}, {8, 10, 13}, {6, 12, 13},  {5, 12, 14},
      {4, 13, 14}, {9, 12, 13}, {9, 11, 14}, {10, 11, 13}, {8, 12, 14},
      {7, 13, 14}, {6, 13, 15}, {5, 14, 15}, {4, 14, 16}};
  return profiles.count(d);
}
void test(vector<Block> &all, int u) {
  retained.clear();
  gen.seed(981175);
  sort(all.begin(), all.end(), [](auto &x, auto &y) {
    return tuple(x.L, preferred(x.d), x.r, x.s, x.d) >
           tuple(y.L, preferred(y.d), y.r, y.s, y.d);
  });
  assert(!all.empty());
  int total = 0, last = all[0].L;
  Rank R;
  cout << "rotation pole " << u << "\n";
  cout << "level dimension free constrained remaining\n";
  for (auto &x : all) {
    if (last != x.L) {
      cout << last << " " << total << " " << R.size() << " " << R.rank << " "
           << R.size() - R.rank << "\n"
           << flush;
      last = x.L;
    }
    total += x.bs.size();
    assert(x.bs.size() <= 1000);
    eliminate(x, all, R, 90, x.L == 7);
    assert(R.size() == int(retained.size()));
  }
  cout << last << " " << total << " " << R.size() << " " << R.rank << " "
       << R.size() - R.rank << "\n";
  cout << "N r s n1 n2 n3 h1 h2 h3 c_pole d_pole\n";
  for (int i = 0; i < R.size(); i++)
    if (R.pivots[i].empty()) {
      auto &[L, r, s, n, b] = retained[i];
      cout << L << " " << r << " " << s;
      for (auto v : n)
        cout << " " << v;
      for (auto v : b.h)
        cout << " " << v;
      cout << " " << b.i + 1 << " " << b.j + 1 << "\n";
    }
}
} // namespace triple_rows
int main(int argc, char **argv) {
  assert(argc == 2);
  ios_base::sync_with_stdio(false);
  cin.tie(nullptr);
  initialize();
  pair_rows::readall(argv[1]);
  array<vector<triple_rows::Block>, 3> all;
  array<int, 3> low{};
  for (triple_rows::Block x; cin >> x.k; x = triple_rows::Block()) {
    assert(x.k == 3);
    x.d.resize(x.k);
    int excess = 0;
    for (auto &a : x.d) {
      cin >> a;
      assert(4 <= a && a <= 26);
      excess += a - 3;
    }
    cin >> x.r >> x.s >> x.u >> x.L;
    assert(cin && is_sorted(x.d.begin(), x.d.end()));
    assert(x.r >= 1 && x.s >= 1 && (x.u == 1 || x.u == 2));
    assert(excess + 2 * x.r + x.s + 3 * x.u == 31);
    assert(x.L == 17 + 2 * (x.k - x.r - x.s - x.u) && x.L >= 3 && x.L <= 17);
    if (x.L < 7) {
      int a = x.calculate();
      assert(a == int(x.bs.size()));
      low[x.u] += a;
    } else {
      V b;
      x.enumerate(b, x.L - 3);
      all[x.u].push_back(std::move(x));
    }
  }
  assert(cin.eof());
  for (int u : {2, 1}) {
    cout << "full linear rank below level 7 " << low[u] << "\n";
    triple_rows::test(all[u], u);
  }
}
