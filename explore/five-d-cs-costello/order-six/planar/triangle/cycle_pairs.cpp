#include "cycle-checks.hpp"
struct Data {
  U m, all, active;
  int target;
};
struct Cand {
  Data data;
  vector<unsigned short> keys;
};
// A full flip, identical or flipped active disks with pair insertions,
// or weak separation at one nonignored label.
bool square, path;
bool conflict(Data x, Data y) {
  int n = __builtin_popcount(x.target ^ y.target);
  if (n == 0 && __builtin_popcountll(x.all ^ y.all) == 2)
    return true;
  if (n == 0 && __builtin_popcountll(x.active ^ y.active) <= 2)
    return true;
  if (n == (square || path ? 1 : 2) && x.active == y.active)
    return true;
  for (int i = 0; i < 54; i += 9) {
    auto a = cuts[(x.m >> i) & 511], b = cuts[(y.m >> i) & 511];
    if ((a.pos & b.neg) | (a.neg & b.pos))
      return true;
  }
  return false;
}
int pack(vector<Data> &A, int u, int cap) {
  if (!cap)
    return 0;
  if (A.size() <= 1)
    return A.size();
  serial++;
  for (auto x : A)
    for (int i = 0; i < 54; i += 9)
      prep(u, (x.m >> i) & 511);
  sort(A.begin(), A.end(), [](Data a, Data b) {
    return a.all < b.all || (a.all == b.all && a.target < b.target);
  });
  int n = A.size();
  assert(n <= 2000);
  static vector<vector<int>> graph;
  graph.resize(n);
  for (int i = 0; i < n; i++) {
    graph[i].clear();
    for (int j = 0; j < i; j++)
      if (conflict(A[i], A[j])) {
        graph[i].push_back(j);
        graph[j].push_back(i);
      }
  }
  vector<int> d(n);
  for (int i = 0; i < n; i++)
    d[i] = graph[i].size();
  int remain = n, classes = 0;
  auto pop = [&](int i) {
    d[i] = -1;
    remain--;
    for (int k : graph[i])
      if (d[k] > 0)
        d[k]--;
  };
  // Start each class with a vertex of least remaining degree.
  while (remain) {
    int i = -1;
    for (int j = 0; j < n; j++)
      if (d[j] >= 0 && (i < 0 || d[j] < d[i]))
        i = j;
    if (++classes >= cap)
      return cap;
    pop(i);
    vector<int> eligible;
    for (int k : graph[i])
      if (d[k] >= 0)
        eligible.push_back(k);
    while (!eligible.empty()) {
      int j = eligible[0];
      for (int t : eligible)
        if (d[t] < d[j])
          j = t;
      pop(j);
      int k = 0;
      for (int t : eligible)
        if (t != j && conflict(A[j], A[t]))
          eligible[k++] = t;
      eligible.resize(k);
    }
  }
  return classes;
}

void test(long long *totals, int power) {
  int cnt;
  cin >> cnt;
  assert(cnt == (path ? 360 : 180));
  vector<P> mats(cnt);
  static int lookup[117649];
  auto index = [](P t) {
    int z = 0;
    for (int i : t)
      z = 7 * z + i;
    return z;
  };
  for (int i = 0; i < cnt; i++) {
    for (int &x : mats[i])
      cin >> x;
    lookup[index(mats[i])] = i;
  }
  struct FT {
    int sign;
    vector<array<int, 3>> tri;
  };

  vector<vector<Cand>> C(4 * cnt);

  int m;
  while (cin >> m && m) {
    int T[13][3];
    for (auto &v : T)
      for (int &j : v)
        cin >> j;
    vector<P> match(m);
    vector<array<int, 8>> spec(m);
    vector<vector<vector<FT>>> W(m);
    for (int j = 0; j < m; j++) {
      for (auto &z : match[j])
        cin >> z;
      int n;
      for (auto &x : spec[j])
        cin >> x;
      cin >> n;
      W[j].resize(n);
      for (auto &u : W[j]) {
        cin >> n;
        u.resize(n);
        for (auto &z : u) {
          cin >> z.sign >> n;
          z.tri.resize(n);
          for (auto &r : z.tri)
            for (int &t : r)
              cin >> t;
        }
      }
    }
    int p[9] = {0, 7, 8, 1, 2, 3, 4, 5, 6};
    do {
      bool ok = true;
      for (auto &v : T)
        for (int r = 0; r < 3; r++)
          if (p[v[r]] == 8 && p[v[(r + 1) % 3]] > p[v[(r + 2) % 3]])
            ok = false;
      if (!ok)
        continue;
      V f;
      f.set();
      for (auto &v : T)
        f &= s[p[v[0]]][p[v[1]]][p[v[2]]];
      if (f.none())
        continue;
      for (int j = 0; j < m;) {
        P t = match[j];
        for (int &a : t)
          a = p[a + 3];
        int pov = spec[j][0], ins = spec[j][1];
        P g;
        copy(spec[j].begin() + 2, spec[j].end(), g.begin());
        if (path) {
          assert(!ins && (pov == 2 || pov == 3));
          if (t[0] > t[5]) {
            reverse(t.begin(), t.end());
            reverse(g.begin(), g.end());
            for (int &i : g)
              i = 5 - i;
            pov = 5 - pov;
          }
        } else {
          if (t[4] > t[5])
            swap(t[4], t[5]);
          if (square) {
            assert(!pov);
            if (t[2] > t[3]) {
              swap(t[2], t[3]);
              swap(g[2], g[3]);
              g[1] ^= 1;
            }
          } else if (t[1] > t[2]) {
            swap(t[1], t[2]);
            swap(g[1], g[2]);
            for (int &v : g)
              if (v == 1 || v == 2)
                v = 3 - v;
            if (pov == 1 || pov == 2)
              pov = 3 - pov;
          }
        }
        assert(g[pov] == pov);
        int k = lookup[index(t)];
        assert(k < cnt && mats[k] == t);
        if (path)
          k = 2 * k + pov - 2;
        else if (!square)
          k = 4 * k + pov;
        // Evaluate simultaneous sign tests for this fixed tight list.
        V good;
        do {
          V h = f;
          for (auto &q : W[j]) {
            V ok;
            for (auto &z : q) {
              V pass;
              for (auto &r : z.tri)
                pass ^= s[p[r[0]]][p[r[1]]][p[r[2]]];
              if (z.sign == ((z.tri.size() & 1) ? -1 : 1))
                pass.flip();
              ok |= pass;
            }
            h &= ok;
            if (h.none())
              break;
          }
          good |= h;

          j++;
        } while (j < m && match[j] == match[j - 1] && spec[j] == spec[j - 1]);
        if (good._Find_first() >= N)
          continue;
        int adj[9] = {};
        for (auto &tri : T)
          for (int r = 0; r < 3; r++) {
            int i = p[tri[r]], j = p[tri[(r + 1) % 3]];
            adj[i] |= 1 << j;
            adj[j] |= 1 << i;
          }
        U code = 0, edge = 0, all = 0;
        int omit = ins ? ((1 << t[4]) | (1 << t[5])) : 0;
        int choices = 0;
        for (int y = 0; y < 6; y++) {
          int trg = g[y];
          int mask = (adj[t[y]] ^ (1 << t[trg])) & ~omit;
          if (y == pov || (ins && y > 3))
            mask = 511;
          if (path) {
            if (y != pov && trg > y)
              choices |= 1 << y;
          } else if (y != pov && y < 4)
            choices |= 1 << (4 * y + trg);
          assert(__builtin_popcount(mask) >= 3);
          code |= U(mask) << (9 * y);
        }
        int bit = 0;
        for (int i = 0; i < 9; i++)
          for (int j = 0; j < i; j++, bit++)
            if (adj[i] & (1 << j)) {
              all |= U(1) << bit;
              if (!(omit & (1 << i)) && !(omit & (1 << j)))
                edge |= U(1) << bit;
            }
        assert(__builtin_popcountll(edge) == (ins ? 15 : 21));
        if (square)
          choices = g[1] - 2 + 2 * g[2] + 4 * g[3];
        C[k].push_back({{code, all, edge, choices}, {}});
        auto &Z = C[k].back().keys;
        Z.reserve(good.count());

        for (int u = good._Find_first(); u < N; u = good._Find_next(u))
          Z.push_back(u);
      }
    } while (next_permutation(p + 3, p + 9));
  }
  vector<int> vals(N);
  vector<vector<Data>> tmp(N);
  int period = path ? 2 : 4;
  for (int k = 0; k < (square ? cnt : period * cnt); k++) {

    for (auto &c : C[k])
      for (int u : c.keys)
        tmp[u].push_back(c.data);
    vector<Cand>().swap(C[k]);
    for (int u = 0; u < N; u++) {
      int v = pack(tmp[u], u, k % period == 0 ? 100000 : vals[u]);
      if (k % period == 0)
        vals[u] = v;
      else
        vals[u] = min(vals[u], v);
      if (k % period == period - 1) {
        long long w = 1;
        for (int j = 0; j < power; j++)
          w *= vals[u];
        totals[u] += w;
      }
      tmp[u].clear();
    }
  }
  assert(cin && m == 0);
}
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  auto keys = init();
  int kind, power;
  long long unit;
  cin >> kind >> power >> unit;
  assert((kind == 3 || kind == 4 || kind == 6) && power >= 4 && unit >= 1);
  square = kind == 4;
  path = kind == 6;
  auto pos = cin.tellg();
  vector<long long> totals(ORBITS + N);
  for (int lo = 0; lo < ORBITS; lo += N) {
    load(keys, lo);
    cin.seekg(pos);
    test(totals.data() + lo, power);
  }
  long long gap = LLONG_MIN;
  for (int i = 0; i < ORBITS; i++)
    gap = max(gap, loss[i] + 6 * ((totals[i] + unit - 1) / unit));
  cout << *max_element(totals.begin(), totals.begin() + ORBITS) << " " << ORBITS
       << " " << gap << endl;
}
