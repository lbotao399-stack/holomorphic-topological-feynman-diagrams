// Upper count of positive Hermite roots by disjoint edge flips.
#include "ternary-checks.hpp"
using U = uint64_t;
constexpr int N = ORBITS;
using V = bitset<N>;
V s[9][9][9];
using P = array<int, 6>;
P mats[15];

int score[N][15][6];
vector<U> avail[N][6];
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

  for (auto &m : mats)
    for (int &i : m)
      cin >> i;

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
  struct Tt {
    int T[13][3];
    U M;
    struct FT {
      int sign, who, tri[6][3];
    };
    vector<FT> W;
  };
  vector<Tt> B[15];
  int m;
  while (cin >> m) {
    assert(m > 0 && m <= 15);
    int T[13][3];
    for (auto &v : T)
      for (int &j : v)
        cin >> j;
    struct FT {
      int mask, sign, tri[6][3];
    };
    vector<FT> W[15];
    P match[15];
    for (int j = 0; j < m; j++) {
      for (auto &z : match[j])
        cin >> z;
      int n;
      cin >> n;
      W[j].resize(n);
      for (auto &z : W[j]) {
        cin >> z.mask >> z.sign;
        for (auto &r : z.tri)
          for (int &t : r)
            cin >> t;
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
        for (int z : {0, 2, 4})
          if (t[z] > t[z + 1])
            swap(t[z], t[z + 1]);
        for (int r : {0, 2, 0})
          if (t[r] > t[r + 2]) {
            swap(t[r], t[r + 2]);
            swap(t[r + 1], t[r + 3]);
          }
        int k = int(find(mats, mats + 15, t) - mats);
        assert(k < 15);

        Tt X;
        X.M = M;
        for (int r = 0; r < 13; r++)
          for (int y = 0; y < 3; y++)
            X.T[r][y] = p[T[r][y]];
        for (auto &z : W[j]) {
          Tt::FT a;
          a.who = p[3 + z.mask] - 1;
          a.sign = z.sign;
          for (int r = 0; r < 6; r++)
            for (int y = 0; y < 3; y++)
              a.tri[r][y] = p[z.tri[r][y]];
          X.W.push_back(a);
        }
        if (!X.W.empty())
          B[k].push_back(move(X));
      }
    } while (next_permutation(p + 3, p + 9));
  }
  int retained = 0;
  for (int j = 0; j < 15; j++) {
    for (auto &X : B[j]) {
      V f;
      f.set();
      for (auto &r : X.T)
        f &= s[r[0]][r[1]][r[2]];
      if (f.none())
        continue;
      V possible[6];
      // A positive forest contribution needs an even number of negative
      // triple signs if the prefactor is positive.
      for (auto &z : X.W) {
        V good;
        for (auto &r : z.tri)
          good ^= s[r[0]][r[1]][r[2]];
        if (z.sign == 1)
          good.flip();
        good &= f;
        possible[z.who] |= good;
      }
      for (int w = 0; w < 6; w++) {
        for (int u = possible[w]._Find_first(); u < N;
             u = possible[w]._Find_next(u))
          avail[u][w].push_back(X.M);
      }
    }
    for (int i = 0; i < N; i++) {
      for (int w = 0; w < 6; w++) {
        auto &u = avail[i][w];
        sort(u.begin(), u.end());
        // At most one positive root in each disjoint pair of neighboring disks.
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
        score[i][j][w] = u.size() - pairs;
        u.clear();
      }
    }
    retained += B[j].size();
  }

  long long largest = 0;
  for (int i = 0; i < N; i++) {
    long long squares = 0;
    for (int j = 0; j < 15; j++) {
      auto &t = score[i][j];
      long long best = *min_element(t, t + 6);
      squares += best * best;
    }
    largest = max(largest, squares);
    loss[i] += 600 * squares;
  }
  cout << retained << " " << orbit_count << " " << largest << " "
       << *max_element(loss, loss + N) << "\n";
}
