// Exact lower ranks for the overlap-to-support maps in mixed-trace.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error "Assertions are required."
#endif
using namespace std;
using I = uint64_t;
using C = uint32_t;
using V = vector<C>;
using M = vector<V>;
#ifdef MIXED_TRACE_THREE
constexpr C p = 251;
constexpr int last_degree = 26;
#else
constexpr C p = 1000003;
constexpr int last_degree = 28;
#endif
C prod(I a, I b) { return a * b % p; }
C power(C a, int n) {
  C v = 1;
  for (; n; n >>= 1, a = prod(a, a))
    if (n % 2)
      v = prod(a, v);
  return v;
}
C inv(C x) {
  assert(x);
  return power(x, p - 2);
}
struct Point {
  C c, d, disc, trace;
  array<M, 29> f;
  array<array<M, 3>, 19> delta;
  M passive[28][7][7];
};
array<vector<M>, 29> phi;
using Triple = array<Point, 3>;
vector<Triple> points;
void initialize() {
  C x;
  cin >> x;
  assert(x == p);
  for (int n = 4; n <= last_degree; n++) {
    int m, b;
    cin >> m >> b;
    assert(n == m && b == (n + 1) / 2);
    phi[n].resize(b, M(b));
    for (auto &row : phi[n])
      for (auto &entry : row) {
        int m;
        cin >> m;
        entry.resize(m);
        for (auto &x : entry)
          cin >> x;
      }
  }
  // Three distinct roots of c^3 - 3 c + J. Avoid J = 0 and J^2 = 4.
  vector<V> roots(p);
  for (C c = 0; c < p; c++) {
    C j = prod(c, 3 + p - prod(c, c));
    if (j > 2 && j < p - 2)
      roots[j].push_back(c);
  }
  for (C j = 3; j < p; j++)
    if (roots[j].size() == 3) {
      Triple vec;
      for (int k = 0; k < 3; k++) {
        auto &z = vec[k];
        z.c = roots[j][k];
        C c2 = prod(z.c, z.c);
        z.d = prod(c2 + p - 1, inv(3));
        z.disc = prod(c2 + p - 4, inv(3)); // Delta in mixed-top.md
        z.trace = inv(prod(c2 + p - 1, 3));
        for (int n = 4; n <= last_degree; n++) {
          int m = phi[n].size();
          z.f[n].resize(m, V(m));
          for (int a = 0; a < m; a++)
            for (int b = 0; b < m; b++) {
              C v = 0;
              for (auto it = phi[n][a][b].rbegin(); it != phi[n][a][b].rend();
                   it++)
                v = (I(v) * z.c + *it) % p;
              z.f[n][a][b] = v;
            }
        }
      }
      points.push_back(std::move(vec));
      if (points.size() == 37)
        break;
    }
  assert(points.size() == 37);
}
struct Basis {
  V h;
  int i, j;
};
struct Profile {
  int k, r, s, u, L;
  V d;
  vector<Basis> bs;
  void enumerate(V &b, int N) {
    int i = b.size();
    if (i == k) {
      for (int j = 0; 2 * j <= N; j++)
        bs.push_back({b, N - 2 * j, j});
      return;
    }
    for (int h = i && d[i] == d[i - 1] ? b.back() : 0;
         h <= N && h < int(phi[d[i]].size()); h++) {
      b.push_back(h);
      enumerate(b, N - h);
      b.pop_back();
    }
  }
  M dual;
  int offset = 0;
  int calculate(bool project = false) {
    V b;
    enumerate(b, L - 3);
    int m = bs.size();
    assert(m > 0 && m < 2000);
    // d^a Delta^q with a - 2q = r - s - 11 - k.
    int x = r - s - 11 - k;
    int q = max(0, (1 - x) / 2), a = x + 2 * q;
    assert(a >= 0 && q >= 0);
    array<V, 29> coeff, weights;
    for (C n : d) {
      coeff[n].resize(phi[n].size());
      weights[n].resize(phi[n].size());
    }
    // Use powers of one linear combination per repeated jet degree.
    // This only selects rows. Every pivot is checked by modular elimination.
    mt19937 gen(981175);
    vector<V> mat(m);
    int rank = 0;
    for (int t = 0; t < m + max(18, m / 4) && rank < m; t++) {
      auto &pts = points[gen() % points.size()];
      for (int i = 0; i < k; i++)
        if (!i || d[i] != d[i - 1])
          for (auto &v : weights[d[i]])
            v = gen() % p;
      // The trace on this fibre is the sum over its three roots.
      vector<I> row(m);
      for (auto &z : pts) {
        for (int i = 0; i < k; i++)
          if (!i || d[i] != d[i - 1]) {
            int n = d[i];
            for (int h = 0; h < int(phi[n].size()); h++) {
              I x = 0;
              for (int j = 0; j < int(phi[n].size()); j++)
                x += I(weights[n][j]) * z.f[n][j][h];
              coeff[n][h] = x % p;
            }
          }
        C E = prod(z.trace, prod(power(z.d, a), power(z.disc, q)));
        for (int i = 0; i < m; i++) {
          auto &b = bs[i];
          C x = prod(E, prod(power(z.c, b.i), power(z.d, b.j)));
          for (int l = 0; l < k; l++)
            x = prod(x, coeff[d[l]][b.h[l]]);
          row[i] += x;
        }
      }
      // At most m < 2000 unreduced products per entry fit in uint64_t.
      for (int i = 0; i < m; i++) {
        C x = row[i] % p;
        if (!x)
          continue;
        if (mat[i].empty()) {
          C u = inv(x);
          mat[i].resize(m);
          for (int j = i; j < m; j++)
            mat[i][j] = prod(u, row[j] % p);
          rank++;
          break;
        }
        const C *v = mat[i].data();
        for (int j = i + 1; j < m; j++)
          row[j] += I(p - x) * v[j];
      }
    }
    // Columns of the right kernel give quotient coordinates.
    if (project && rank < m) {
      dual = M(m, V(m - rank));
      int j = 0;
      for (int i = m - 1; i >= 0; i--) {
        if (mat[i].empty()) {
          dual[i][j++] = 1;
          continue;
        }
        vector<I> tmp(m - rank);
        for (int h = i + 1; h < m; h++)
          if (mat[i][h]) {
            for (int l = 0; l < m - rank; l++)
              tmp[l] += I(mat[i][h]) * dual[h][l];
          }
        for (int l = 0; l < m - rank; l++)
          dual[i][l] = (p - tmp[l] % p) % p;
      }
      assert(j == m - rank);
    }
    return rank;
  }
};
#include "mixed-trace-next.hpp"
#include "mixed-trace-pair.hpp"
#ifdef MIXED_TRACE_THREE
#include "mixed-trace-three.hpp"
#else
int main(int argc, char **argv) {
  assert(argc == 1 || argc == 2 || (argc == 3 && string(argv[1]) == "--pairs"));
  ios_base::sync_with_stdio(false);
  cin.tie(nullptr);
  initialize();
  if (argc == 3) {
    pair_test(argv[2]);
    return 0;
  }
  map<int, array<I, 5>> summary;
  for (Profile x; cin >> x.k; x = Profile()) {
    assert(x.k > 0 && x.k <= 25);
    x.d.resize(x.k);
    int excess = 0;
    for (auto &a : x.d) {
      cin >> a;
      assert(a >= 4 && a <= 28);
      excess += a - 3;
    }
    cin >> x.r >> x.s >> x.u >> x.L;
    assert(cin && is_sorted(x.d.begin(), x.d.end()));
    assert(x.r >= 1 && x.s >= 1 && (x.u == 1 || x.u == 2));
    assert(excess + 2 * x.r + x.s + 3 * x.u == 31);
    assert(x.L == 17 + 2 * (x.k - x.r - x.s - x.u) && x.L >= 3 && x.L <= 11);
    int rank = x.calculate(argc == 2);
    auto &b = summary[x.L];
    b[0]++;
    b[1] += x.bs.size();
    b[2] += rank;
    if (int(x.bs.size()) != rank)
      b[3]++;
    b[4] = max<I>(b[4], x.bs.size());
    if (argc == 2 && int(x.bs.size()) != rank) {
      assert(x.L == 11 && x.d.back() <= 18);
      Key key{x.u, x.r, x.s, x.d};
      assert(!targets.count(key));
      targets[key] = std::move(x);
    }
  }
  assert(cin.eof() && summary.size() == 5);
  cout << "level profiles dimension rank_at_least not_full max_block\n";
  for (auto &[l, b] : summary) {
    if (l < 11)
      assert(b[1] == b[2]);
    cout << l << " " << b[0] << " " << b[1] << " " << b[2] << " " << b[3] << " "
         << b[4] << "\n";
  }
  if (argc == 2)
    first_transition(argv[1]);
}
#endif
