// The two-center trees on six labels. Use the shared residual hull tests.
#include "two-centers-hulls.hpp"
long long test(int leaves, vector<int> &squares) {
  int cnt;
  cin >> cnt;
  assert(cnt == (leaves == 1 ? 120 : 90));
  vector<P> mats(cnt);
  for (auto &m : mats)
    for (int &i : m)
      cin >> i;
  struct FT {
    int sign;
    vector<array<int, 3>> tri;
  };

  vector<vector<Cand>> C(2 * cnt);
  long long retained = 0;

  int m;
  while (cin >> m && m) {
    int T[13][3];
    for (auto &v : T)
      for (int &j : v)
        cin >> j;
    vector<P> match(m);
    vector<int> pivot(m);
    vector<vector<vector<FT>>> W(m);
    for (int j = 0; j < m; j++) {
      for (auto &z : match[j])
        cin >> z;
      int n;
      cin >> pivot[j] >> n;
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
        int who = pivot[j];
        // In the symmetric case canonicalize which center comes first.
        if (leaves == 2 && t[0] > t[1]) {
          swap(t[0], t[1]);
          swap(t[2], t[4]);
          swap(t[3], t[5]);
          who ^= 1;
        }
        sort(t.begin() + 2, t.begin() + 2 + leaves);
        sort(t.begin() + 2 + leaves, t.end());
        int k =
            int(find(mats.begin(), mats.end(), t) - mats.begin()) + cnt * who;
        assert(k < cnt * (who + 1));
        // Union over tight choices at the nonpivot center.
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
        } while (j < m && match[j] == match[j - 1] && pivot[j] == pivot[j - 1]);
        if (good._Find_first() >= N)
          continue;
        int adj[9] = {};
        for (auto &tri : T)
          for (int r = 0; r < 3; r++) {
            int i = p[tri[r]], j = p[tri[(r + 1) % 3]];
            adj[i] |= 1 << j;
            adj[j] |= 1 << i;
          }
        U code = 0;
        for (int y = 2; y < 6; y++) {
          int mask = adj[t[y]] ^ (1 << t[y < 2 + leaves ? 0 : 1]);
          assert(__builtin_popcount(mask) >= 3);
          code |= U(mask) << (9 * (y - 2));
        }
        C[k].push_back({code, 0, {}});
        auto &Z = C[k].back().keys;
        Z.reserve(good.count());
        for (int u = good._Find_first(); u < N; u = good._Find_next(u))
          Z.push_back(u);
      }
    } while (next_permutation(p + 3, p + 9));
  }
  vector<int> vals(N);
  vector<vector<U>> tmp(N);
  for (int i = 0; i < cnt; i++)
    for (int y = 0; y < 2; y++) {
      int k = i + y * cnt;
      for (auto &c : C[k])
        for (int u : c.keys)
          tmp[u].push_back(c.m);
      vector<Cand>().swap(C[k]);
      for (int u = 0; u < N; u++) {
        int v = pack(tmp[u], u);
        if (y == 0)
          vals[u] = v;
        else {
          v = min(v, vals[u]);
          squares[u] += v * v;
        }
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
  vector<int> A(N), B(N);
  for (auto [r, p] : vector<pair<int, vector<int> *>>{{1, &A}, {2, &B}}) {
    auto count = test(r, *p);
    cout << count << " " << *max_element(p->begin(), p->end()) << " ";
  }
  long long gap = -1000000000000LL;
  for (int u = 0; u < N; u++) {
    long long total = 2LL * A[u] + 3LL * B[u];
    gap = max(gap, loss[u] + 6000 * total);
  }
  cout << N << " " << gap << "\n";
}
