#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
constexpr int p = PRIME;
static_assert(p == 1009 || p == 1013);
int md(int x) { return (p + x % p) % p; }
using Vec = array<int, 4>;
int lead(Vec a, Vec b) { return md(a[0] * b[1] - a[1] * b[0]); }
int sym(Vec a, Vec b) {
  return md(a[0] * b[2] + a[1] * b[3] - a[2] * b[0] - a[3] * b[1]);
}
int inv[p];
mt19937 rng(108);
// Endpoint jets at (1,0),(0,1), followed by the value at (1,1).
struct Poly {
  int a, da, b, db, c;
  Poly operator*(const Poly &y) const {
    return {a * y.a % p, (a * y.da + da * y.a) % p, b * y.b % p,
            (b * y.db + db * y.b) % p, c * y.c % p};
  }
  int cut(bool both) { return c - b - db - (both ? (a + da) : 0); }
};
Poly lin(bool f, int x, int y) {
  return f ? Poly{x, y, y, x, (x + y) % p} : Poly{x, 0, x, 0, x};
}
struct Test {
  int sign, k;
  Poly vals[9];
};
// Pair a Hamiltonian with another entry and alternate each kind of argument.
vector<Test> tests(int h, int v) {
  int n = h + v;
  array<Vec, 4> points;
  for (auto &r : points)
    for (auto &x : r)
      x = rng() % p;
  vector<Test> ts;
  for (int i = 0; i <= h; i++)
    for (int j = i + 1; j <= n; j++) {
      int sg = (i % 2 ? -1 : 1) * sym(points[i], points[j]);
      array<int, 3> perm{};
      for (int k = 0; k < n; k++)
        perm[k] = k + (k >= i);
      do {
        Test t{};
        t.sign = sg;
        Vec a[3], b[3];
        for (int k = 0; k < n; k++) {
          a[k] = points[perm[k] == j ? i : perm[k]];
          b[k] = points[perm[k]];
          if (perm[k] == j)
            t.k = k;
          for (int l = 0; l < k; l++)
            if (perm[l] > perm[k])
              t.sign = -t.sign;
        }
        int q = 0;
        for (int k = 0; k < n; k++)
          t.vals[q++] = lin(k == t.k, a[k][0], b[k][0]);
        for (auto fn : {lead, sym})
          for (int k = 0; k < n; k++)
            for (int l = k + 1; l < n; l++)
              t.vals[q++] =
                  lin(k == t.k || l == t.k, fn(a[k], a[l]), fn(b[k], b[l]));
        ts.push_back(t);
      } while (next_permutation(perm.begin(), perm.begin() + h) ||
               next_permutation(perm.begin() + h, perm.begin() + n));
    }
  return ts;
}
struct Col {
  int ord[3];
  vector<int> slots;
};
int rankfd(int h, int v, int N, int goal) {
  if (!N)
    return 0;
  int n = h + v;
  vector<Col> cols(N);
  for (Col &c : cols) {
    for (int i = 0; i < n; i++)
      cin >> c.ord[i];
    int l;
    cin >> l;
    c.slots.resize(l);
    for (auto &z : c.slots)
      cin >> z;
  }
  vector<vector<int>> rows(N);
  int rank = 0;
  for (int z = 0; z < goal + 4 && rank < goal && rank < N; z++) {
    auto ts = tests(h, v);
    vector<int> row(N);
    for (auto &t : ts)
      for (int k = 0; k < N; k++) {
        auto &c = cols[k];
        bool both = t.k < h;
        if (c.ord[t.k] < (both ? 4 : 2))
          continue;
        Poly f{1, 0, 1, 0, 1};
        for (int x : c.slots)
          f = f * t.vals[x];
        row[k] += t.sign * f.cut(both);
      }
    for (int &u : row)
      u = md(u);
    for (int i = 0; i < N; i++) {
      int x = row[i] % p;
      if (x == 0)
        continue;
      if (rows[i].empty()) {
        int z = inv[x];
        for (int k = i; k < N; k++)
          row[k] = row[k] % p * z % p;
        rows[i] = row;
        rank++;
        break;
      }
      for (int k = i; k < N; k++)
        row[k] += (p - x) * rows[i][k];
    }
  }
  return rank;
}
int main() {
  ios::sync_with_stdio(false);
  for (int i = 1; i < p; i++)
    inv[i] = i == 1 ? 1 : p - p / i * inv[p % i] % p;
  int h, v, s, a, b, d, n, m;
  while (cin >> h >> v >> s >> a >> b >> d >> n >> m) {
    assert(n < 2000 && m < 2000);
    int u = rankfd(h - 1, v, n, d);
    int w = rankfd(h, v, m, d - u);
    cout << h << " " << v << " " << s << " " << a << " " << b << " " << d << " "
         << u << " " << w << " " << d - u - w << endl;
  }
}
