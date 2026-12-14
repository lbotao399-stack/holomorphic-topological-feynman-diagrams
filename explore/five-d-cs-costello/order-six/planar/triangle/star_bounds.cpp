// Forest tests for stars with three or five leaves.
#include "ternary-checks.hpp"
using U = uint64_t;
constexpr int N = ORBITS;
using V = bitset<N>;
V s[9][9][9];
using P = array<int, 6>;
vector<U> avail[N];
long long test(int r, long long &largest) {
  const int cnt = r == 3 ? 60 : 6;
  vector<P> mats(cnt);
  for (auto &m : mats)
    for (int &i : m)
      cin >> i;
  struct Tt {
    int T[13][3];
    U M;
    struct FT {
      int sign;
      vector<array<int, 3>> tri;
    };
    vector<vector<FT>> W;
  };
  vector<Tt> B[60];

  int m;
  while (cin >> m && m) {
    int T[13][3];
    for (auto &v : T)
      for (int &j : v)
        cin >> j;
    vector<P> match(m);
    vector<vector<vector<Tt::FT>>> W(m);
    for (int j = 0; j < m; j++) {
      for (auto &z : match[j])
        cin >> z;
      int n;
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
      U M = 0;
      for (auto &r : T)
        for (int u = 0; u < 3; u++) {
          int i = p[r[u]], j = p[r[(u + 1) % 3]];
          if (i > j)
            swap(i, j);
          M |= 1ULL << ((j * (j - 1)) / 2 + i);
        }
      for (int j = 0; j < m; j++) {
        P t = match[j];
        for (int &a : t)
          a = p[a + 3];
        sort(t.begin() + 1, t.begin() + 1 + r);
        if (t[4] > t[5])
          swap(t[4], t[5]);
        int k = int(find(mats.begin(), mats.end(), t) - mats.begin());
        assert(k < cnt);

        Tt X;
        X.M = M;
        for (int r = 0; r < 13; r++)
          for (int y = 0; y < 3; y++)
            X.T[r][y] = p[T[r][y]];

        X.W = W[j];
        for (auto &q : X.W)
          for (auto &v : q)
            for (auto &r : v.tri)
              for (auto &t : r)
                t = p[t];
        B[k].push_back(move(X));
      }
    } while (next_permutation(p + 3, p + 9));
  }
  vector<long long> squares(N);
  long long retained = 0;
  for (int j = 0; j < cnt; j++) {
    for (auto &X : B[j]) {
      V f;
      f.set();
      for (auto &r : X.T)
        f &= s[r[0]][r[1]][r[2]];
      if (f.none())
        continue;

      // Every gauge must allow a positive term.
      for (auto &q : X.W) {
        V ok;
        for (auto &z : q) {
          V good;
          for (auto &r : z.tri)
            good ^= s[r[0]][r[1]][r[2]];
          if (z.sign == ((z.tri.size() & 1) ? -1 : 1))
            good.flip();
          ok |= good;
        }
        f &= ok;
        if (f.none())
          break;
      }
      for (int u = f._Find_first(); u < N; u = f._Find_next(u))
        avail[u].push_back(X.M);
    }
    for (int i = 0; i < N; i++) {
      auto &u = avail[i];
      sort(u.begin(), u.end());
      // Several active sets may certify the same labelled disk.
      u.erase(unique(u.begin(), u.end()), u.end());
      assert(u.size() < 10000);
      vector<vector<int>> g(u.size());
      for (int x = 1; x < (int)u.size(); x++)
        for (int y = 0; y < x; y++)
          if (__builtin_popcountll(u[x] ^ u[y]) == 2)
            g[x].push_back(y), g[y].push_back(x);
      vector<int> m(u.size(), 0);
      int pairs = 0;
      while (1) {
        int best = -1, nd = 10000;
        for (int x = 0; x < (int)u.size(); x++)
          if (!m[x]) {
            int k = 0;
            for (int y : g[x])
              k += !m[y];
            if (!k) {
              m[x] = 1;
              continue;
            }
            if (k < nd)
              nd = k, best = x;
          }
        if (best < 0)
          break;
        int yb = -1;
        nd = 10000;
        for (int y : g[best])
          if (!m[y]) {
            int k = 0;
            for (int z : g[y])
              k += !m[z];
            if (k < nd)
              yb = y, nd = k;
          }
        assert(yb >= 0 && !m[best] && !m[yb] &&
               __builtin_popcountll(u[best] ^ u[yb]) == 2);
        m[best] = m[yb] = 1;
        pairs++;
      }
      long long packed = u.size() - pairs;
      squares[i] += packed * packed;
      u.clear();
    }
    retained += B[j].size();
  }
  largest = *max_element(squares.begin(), squares.end());
  if (r == 3)
    for (int k = 0; k < N; k++)
      loss[k] += 200 * squares[k];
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
  long long large3, large5;
  long long n3 = test(3, large3), n5 = test(5, large5);
  assert(cin);
  cout << n3 << " " << n5 << " " << orbit_count << " " << large3 << " "
       << large5 << " " << *max_element(loss, loss + N) << "\n";
}
