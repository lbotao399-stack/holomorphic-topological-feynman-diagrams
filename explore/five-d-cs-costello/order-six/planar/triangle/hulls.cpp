// A joint packing of the matchings and the stars.
#include "hull-checks.hpp"
struct Data {
  U m, all, active;
  bool paired;
};
struct Cand {
  Data data;
  vector<unsigned short> keys;
};
// A full flip, identical or flipped active disks with pair insertions,
// or weak separation at one nonignored label.
bool conflict(Data x, Data y) {
  if (__builtin_popcountll(x.all ^ y.all) == 2)
    return true;
  if (x.paired && y.paired && __builtin_popcountll(x.active ^ y.active) <= 2)
    return true;
  for (int i = 0; i < 54; i += 9) {
    auto a = cuts[(x.m >> i) & 511], b = cuts[(y.m >> i) & 511];
    if ((a.pos & b.neg) | (a.neg & b.pos))
      return true;
  }
  return false;
}
int pack(vector<Data> &A, int u) {
  if (A.size() <= 1)
    return A.size();
  serial++;
  for (auto x : A)
    for (int i = 0; i < 54; i += 9)
      prep(u, (x.m >> i) & 511);
  sort(A.begin(), A.end(), [](Data a, Data b) { return a.all < b.all; });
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
    classes++;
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
long long test(int leaves, vector<int> &squares) {
  int cnt;
  cin >> cnt;
  assert(cnt == (leaves == 1 ? 90 : leaves == 3 ? 60 : 6));
  vector<P> mats(cnt);
  for (auto &m : mats)
    for (int &i : m)
      cin >> i;
  struct FT {
    int sign;
    vector<array<int, 3>> tri;
  };

  vector<vector<Cand>> C(cnt);
  long long retained = 0;

  int m;
  while (cin >> m && m) {
    int T[13][3];
    for (auto &v : T)
      for (int &j : v)
        cin >> j;
    vector<P> match(m);
    vector<int> act(m), two(m);
    vector<vector<vector<FT>>> W(m);
    for (int j = 0; j < m; j++) {
      for (auto &z : match[j])
        cin >> z;
      int n;
      cin >> act[j] >> two[j] >> n;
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
        sort(t.begin() + 1, t.begin() + leaves + 1);
        for (int d = leaves + 1; d < 6; d += 2)
          if (t[d] > t[d + 1])
            swap(t[d], t[d + 1]);
        if (leaves == 1 && t[2] > t[4]) {
          swap(t[2], t[4]);
          swap(t[3], t[5]);
        }
        int k = int(find(mats.begin(), mats.end(), t) - mats.begin());
        assert(k < cnt);
        // Relabel the active mask, including all three exterior corners.
        int active = 1 + 128 + 256;
        for (int l = 0; l < 6; l++)
          if ((act[j] >> l) & 1)
            active |= 1 << p[l + 3];
        bool paired = two[j];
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
          retained++;
          j++;
        } while (j < m && match[j] == match[j - 1]);
        if (good._Find_first() >= N)
          continue;
        int adj[9] = {};
        for (auto &tri : T)
          for (int r = 0; r < 3; r++) {
            int i = p[tri[r]], j = p[tri[(r + 1) % 3]];
            adj[i] |= 1 << j;
            adj[j] |= 1 << i;
          }
        U all = 0, red = 0, code = 0;
        int bit = 0;
        for (int a = 0; a < 9; a++)
          for (int b = 0; b < a; b++, bit++)
            if (adj[a] & (1 << b)) {
              all |= U(1) << bit;
              if ((active & (1 << a)) && (active & (1 << b)))
                red |= U(1) << bit;
            }
        assert(__builtin_popcountll(all) == 21);
        assert(__builtin_popcountll(red) == 3 * __builtin_popcount(active) - 6);
        for (int y = 0; y < 6; y++) {
          int label = t[y], mate = t[(y > 0 && y <= leaves) ? 0 : (y ^ 1)];
          // Keep an offset vertex itself in its residual hull.
          int hull = adj[label] ^ (1 << mate);
          if (y == 0 && leaves > 1)
            hull = 511;
          else if (y == 0 || !(active & (1 << label)))
            hull |= 1 << label;
          else
            hull &= active;
          assert(__builtin_popcount(hull) >= 3);
          code |= U(hull) << (9 * y);
        }
        C[k].push_back({{code, all, red, paired}, {}});
        auto &Z = C[k].back().keys;
        Z.reserve(good.count());
        for (int u = good._Find_first(); u < N; u = good._Find_next(u))
          Z.push_back(u);
      }
    } while (next_permutation(p + 3, p + 9));
  }
  vector<int> vals(N);
  vector<vector<Data>> tmp(N);
  int period = leaves == 1 ? 6 : 1;
  for (int k = 0; k < cnt; k++) {
    for (auto &x : C[k])
      for (int u : x.keys)
        tmp[u].push_back(x.data);
    vector<Cand>().swap(C[k]);
    for (int u = 0; u < N; u++) {
      int v = pack(tmp[u], u);
      if (k % period == 0)
        vals[u] = v;
      else
        vals[u] = min(vals[u], v);
      if (k % period == period - 1)
        squares[u] += vals[u] * vals[u];
      tmp[u].clear();
    }
  }
  assert(cin && m == 0);
  return retained;
}
int main() {
  vector<Key> key_list;
  for (int &p : prices)
    cin >> p;
  for (int &p : area)
    cin >> p;
  for (int i = 0; i < 1428; i++) {
    int id, value;
    cin >> id >> value;
    assert(id > 0 && id < (1 << 19));
    price_by_tree[id] = value;
  }
  assert(cin);
  orientations();
  int orbit_count = 0;
  for (auto const &[key, state] : states) {
    for (int j = 0; j < 56; j++)
      bits[j] = (key >> j) & 1;
    array<int, 3> sides{0, 7, 8};
    bool first = true;
    long long score = 0;
    do {
      Key s = change(sides[0], sides[1], sides[2]);
      if (s < key) {
        first = false;
        break;
      }
      score -= states.at(s).price;
    } while (next_permutation(sides.begin(), sides.end()));
    if (!first)
      continue;
    score -= 6 * bonus();
    array<int, 6> order{1, 2, 3, 4, 5, 6};
    do {
      score -= 6LL * price_by_tree[tree(order.data(), 6, 0, 7, 8)];
    } while (next_permutation(order.begin(), order.end()));
    assert(orbit_count < ORBITS);
    key_list.push_back(key);
    loss[orbit_count++] = score;
  }
  assert(orbit_count == ORBITS);

  int nb = 0;
  for (U mm : key_list) {
    int z = 0;
    for (int a = 0; a < 9; a++)
      for (int b = a + 1; b < 9; b++)
        for (int c = b + 1; c < 9; c++) {
          bool ok = c == 8 || ((mm >> z++) & 1);
          if (ok)
            s[a][b][c].set(nb), s[b][c][a].set(nb), s[c][a][b].set(nb);
          else
            s[a][c][b].set(nb), s[b][a][c].set(nb), s[c][b][a].set(nb);
        }
    nb++;
  }
  assert(nb == N);
  start();
  vector<int> A(N), B(N), D(N);
  for (auto [r, p] :
       vector<pair<int, vector<int> *>>{{1, &A}, {3, &B}, {5, &D}}) {
    auto count = test(r, *p);
    cout << count << " " << *max_element(p->begin(), p->end()) << " ";
  }
  long long gap = -1000000000000LL;
  for (int u = 0; u < N; u++) {
    long long total = 120LL * A[u] + 26LL * B[u] + 29LL * D[u];
    gap = max(gap, loss[u] + 6000 * total);
  }
  cout << N << " " << gap << "\n";
}
