#include <array>
#include <cstdint>

#include <algorithm>
#include <cassert>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
constexpr int P = 251;
#ifdef AXIS
constexpr int N = 41, T = 18;
#else
constexpr int N = 33, T = 6;
#endif
// Values on lambda=0,...,N-1 determine every integrand.

typedef array<int, N> E;
typedef array<int, T + 1> R;
typedef array<int, 9> S;
struct Profile {
  int c;
  R mask;
};
struct Target {
  int c;
  S g;
  vector<int> y;
};
struct Col {
  int j = -1;
  array<E, T + 1> v = {};
  unordered_map<int, int> add;
};
vector<Target> ell;
vector<Col> cols(1);
unordered_map<uint64_t, vector<Profile>> profiles;
// A word has nine slots. Index its q-power histogram by the sorted
// list of nine q powers, using five bits for each.
uint64_t code(R mask) {
  uint64_t h = 0;
  for (int j = 1; j <= T; j++)
    for (int i = 0; i < mask[j]; i++)
      h = (h << 5) | j;
  return h;
}
bool zero(E const &a) {
  return none_of(a.begin(), a.end(), [](int x) { return x; });
}
const E one = []() {
  E x;
  x.fill(1);
  return x;
}();

struct Key {
  int mask, n;
  array<uint16_t, 9> a;
  bool operator==(Key const &o) const {
    return mask == o.mask && n == o.n && a == o.a;
  }
};
struct KH {
  size_t operator()(Key const &k) const {
    size_t r = k.mask;
    for (int u = 0; u < k.n; u++)
      r = (r * 8191) ^ k.a[u];
    return r;
  }
};
unordered_map<Key, E, KH> cacheDet;
// Expand by the first column. The row mask indexes powers of p.
E const &det(int m, int const *a, int n) {
  if (n == 0)
    return one;
  if (n == 1)
    return cols[*a].v[__builtin_ctz(m)];
  Key key = {m, n, {}};
  for (int j = 0; j < n; j++)
    key.a[j] = a[j];
  auto [i, ok] = cacheDet.try_emplace(key);
  E &r = i->second;
  if (ok) {
    int s = 1;
    for (int k = m; k; k &= (k - 1)) {
      int bit = k & (-k);
      E const &v = cols[a[0]].v[__builtin_ctz(bit)];
      if (!zero(v)) {
        E const &u = det(m ^ bit, a + 1, n - 1);
        for (int c = 0; c < N; c++)
          r[c] += s * v[c] * u[c];
      }
      s = -s;
    }
    for (int &x : r)
      x %= P;
  }
  return r;
}
long long countA = 0, countB = 0, countC = 0, countD = 0;
E total = {};
E sums = {};
void contract(S const &g) {
  countA++;
  R cnt = {};
  S h = {};
  int sg = 1;
  for (int i = 0; i < 9; i++) {
    int j = cols[g[i]].j;
    cnt[j]++;

    int k = i;
    for (; k > 0 && cols[h[k - 1]].j > j; k--) {
      h[k] = h[k - 1];
      sg = -sg;
    }
    h[k] = g[i];
  }
  auto idx = profiles.find(code(cnt));
  if (idx == profiles.end())
    return;
  auto &pr = idx->second;
  countB++;
#ifndef AXIS
  E const *ds[T + 1][1 << (T + 1)] = {};
#endif
  for (auto const &p : pr) {
    countC++;
    E e;
    e.fill(sg * p.c);
    int u = 0;
    for (int j = 0; j <= T; j++)
      if (cnt[j]) {
#ifdef AXIS
        E const &t = det(p.mask[j], h.data() + u, cnt[j]);
#else
        auto &d = ds[j][p.mask[j]];
        if (!d)
          d = &det(p.mask[j], h.data() + u, cnt[j]);
        E const &t = *d;
#endif
        if (zero(t))
          goto skip;
        u += cnt[j];
        for (int b = 0; b < N; b++)
          e[b] = e[b] * t[b] % P;
      }
    countD++;
    for (int b = 0; b < N; b++)
      sums[b] += e[b];
    if (countD % 500000 == 0)
      for (int b = 0; b < N; b++)
        sums[b] %= P;
  skip:;
  }
}
// Assign equal Y factors to nondecreasing slots, with no factorial.
void visit(S &g, vector<int> const &y, int k, int start = 0) {
  if (k == int(y.size()))
    return contract(g);
  int v = y[k];
  for (int i = start; i < 9; i++) {
    int a = g[i];
    auto z = cols[a].add.find(v);
    if (z == cols[a].add.end())
      continue;
    g[i] = z->second;
    visit(g, y, k + 1, k + 1 < int(y.size()) && y[k + 1] == v ? i : 0);
    g[i] = a;
  }
}
int add(int n, int id) {
  auto it = cols[n].add.find(id);
  if (it != cols[n].add.end())
    return it->second;
  int t = cols.size();
  cols[n].add[id] = t;
  cols.emplace_back();
  return t;
}
int main() {
  int a, b, c;
  cin >> a >> b >> c;
  for (int i = 0; i < a; i++) {
    Profile p = {};
    R cnt = {};
    cin >> p.c;
    for (int u = 0; u < 9; u++) {
      int h;
      cin >> h;
      int j = h / (T + 2), k = h % (T + 2);
      assert(0 <= j && j <= T && 0 <= k && k <= T);
      assert(!(p.mask[j] & (1 << k)));
      p.mask[j] |= 1 << k;
      cnt[j]++;
    }
    profiles[code(cnt)].push_back(p);
  }
  for (int i = 0; i < b; i++) {
    Target t;
    int n;
    cin >> t.c >> n;
    for (auto &g : t.g)
      cin >> g;
    for (int j = 9; j < n; j++) {
      int v;
      cin >> v;
      t.y.push_back(v);
    }
    ell.push_back(t);
  }
  for (int i = 0; i < c; i++) {
    int n, id = 0, m, j;
    cin >> n;
    for (int l = 0; l < n; l++) {
      int v;
      cin >> v;
      id = add(id, v);
    }
    cin >> j >> m;
    assert(cols[id].j == -1 || cols[id].j == j);
    cols[id].j = j;
    R k;
    for (int &v : k)
      cin >> v;
    for (int b = 0; b < N; b++) {
      int r = 0;
      for (int p = T; p >= 0; p--)
        r = (r * b + k[p]) % P;
      cols[id].v[m][b] = r;
    }
  }
  for (int i = 1; i < (int)cols.size(); i++)
    assert(cols[i].j != -1);
  assert(cin && cols.size() < 65536);
  cacheDet.reserve(250000);
  int nz = 0;
  for (auto &t : ell) {
    for (int &g : t.g)
      g = cols[0].add.at(g);
    sums.fill(0);
    visit(t.g, t.y, 0);
    for (int &v : sums)
      v %= P;
    nz += !zero(sums);
    for (int j = 0; j < N; j++)
      total[j] = (total[j] + t.c * sums[j]) % P;
  }
  cout << "Assignments, matched, profile products, nonzero minors, cached, "
          "targets "
       << countA << " " << countB << " " << countC << " " << countD << " "
       << cacheDet.size() << " " << nz << endl;
  for (int v : total)
    cout << (v + P) % P << " ";
  cout << endl;
}
