// Signed path candidates on all corner orbits and simultaneous leaf
// restrictions.
#include "ternary-checks.hpp"
using U = uint64_t;
constexpr int N = ORBITS;
using V = bitset<N>;
V s[9][9][9];
using P = array<int, 6>;
// Masks of the 36 weak sidedness tests per point and per residual hull.
struct Hull {
  U pos, neg;
};
Hull cuts[512], pts[ORBITS][9];
void start() {
  U all = (U(1) << 36) - 1;
  for (int u = 0; u < N; u++)
    for (int t = 0; t < 9; t++) {
      U a = all, b = all;
      int d = 0;
      for (int i = 0; i < 9; i++)
        for (int j = 0; j < i; j++) {
          if (s[t][j][i].test(u))
            b ^= U(1) << d;
          if (s[t][i][j].test(u))
            a ^= U(1) << d;
          d++;
        }
      pts[u][t] = {a, b};
    }
}
int stamp[512], serial;
void prep(int u, int t) {
  if (stamp[t] == serial)
    return;
  stamp[t] = serial;
  auto a = pts[u][__builtin_ctz(t)];
  for (int v = t & (t - 1); v; v &= v - 1) {
    auto b = pts[u][__builtin_ctz(v)];
    a.pos &= b.pos;
    a.neg &= b.neg;
  }
  cuts[t] = a;
}
struct Cand {
  U m, edge;
  vector<unsigned short> keys;
};
int pack(vector<U> &A, int u) {
  if (A.size() < 2)
    return A.size();
  serial++;
  for (U x : A)
    for (int i = 0; i < 36; i += 9)
      prep(u, (x >> i) & 511);
  sort(A.begin(), A.end(), [](U a, U b) {
    int r = __builtin_popcountll(a), t = __builtin_popcountll(b);
    return r < t || (r == t && a < b);
  });
  static vector<vector<U>> parts;
  int n = 0;
  // First fit, requiring pairwise separation within each part.
  for (U x : A) {
    int k = 0;
    for (; k < n; k++) {
      bool fail = false;
      for (U y : parts[k]) {
        bool opp = false;
        for (int i = 0; i < 36; i += 9) {
          auto a = cuts[(x >> i) & 511], b = cuts[(y >> i) & 511];
          if ((a.pos & b.neg) | (a.neg & b.pos)) {
            opp = true;
            break;
          }
        }
        if (!opp) {
          fail = true;
          break;
        }
      }
      if (!fail)
        break;
    }
    if (k == n) {
      n++;
      if (parts.size() < n)
        parts.emplace_back();
      else
        parts[k].clear();
    }
    parts[k].push_back(x);
  }
  return n;
}
long long test(int r, int n, vector<int> &squares) {
  const int cnt = 360;
  vector<P> mats(cnt);
  for (auto &m : mats)
    for (int &i : m)
      cin >> i;
  struct FT {
    int sign;
    vector<array<int, 3>> tri;
  };

  vector<Cand> C[cnt];
  long long retained = 0;

  int m;
  while (cin >> m && m) {
    int T[13][3];
    for (auto &v : T)
      for (int &j : v)
        cin >> j;
    vector<P> match(m);
    vector<vector<vector<FT>>> W(m);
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
      for (int j = 0; j < m;) {
        P t = match[j];
        for (int &a : t)
          a = p[a + 3];
        if (t[4] > t[5])
          swap(t[4], t[5]);
        int k = int(find(mats.begin(), mats.end(), t) - mats.begin());
        assert(k < cnt);
        if (k % 180 % n != r) {
          do {
            j++;
          } while (j < m && match[j] == match[j - 1]);
          continue;
        }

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
        // Collapse insertions by the active edge mask. 511 disables a hull
        // test.
        bool ins = __builtin_popcount(adj[t[4]]) == 3 ||
                   __builtin_popcount(adj[t[5]]) == 3;
        int omit = ins ? ((1 << t[4]) | (1 << t[5])) : 0;
        auto mask = [&](int i) {
          if (ins && i > 3)
            return 511;
          int x = (adj[t[i]] ^ (1 << t[i ^ 1])) & ~omit;
          assert(__builtin_popcount(x) >= 3);
          return x;
        };
        U m = mask(0) | (U(mask(3)) << 9) | (U(mask(4)) << 18) |
              (U(mask(5)) << 27),
          edge = 0;
        if (ins) {
          int bit = 0;
          for (int a = 0; a < 9; a++)
            for (int b = 0; b < a; b++, bit++)
              if (!(omit & (1 << a)) && !(omit & (1 << b)) &&
                  (adj[a] & (1 << b)))
                edge |= U(1) << bit;
          assert(__builtin_popcountll(edge) == 15);
        }
        C[k].push_back({m, edge, {}});
        auto &Z = C[k].back().keys;
        Z.reserve(good.count());
        for (int u = good._Find_first(); u < N; u = good._Find_next(u))
          Z.push_back(u);
      }
    } while (next_permutation(p + 3, p + 9));
  }
  vector<int> vals(N);
  vector<vector<U>> tmp(N);
  vector<U> last(N);
  for (int l = r; l < 180; l += n)
    for (int b = 0; b < 2; b++) {
      int k = l + 180 * b;
      sort(C[k].begin(), C[k].end(),
           [](const Cand &a, const Cand &b) { return a.edge < b.edge; });
      fill(last.begin(), last.end(), 0);
      for (auto &X : C[k])
        for (int u : X.keys) {
          if (X.edge && last[u] == X.edge)
            continue;
          last[u] = X.edge;
          tmp[u].push_back(X.m);
        }
      vector<Cand>().swap(C[k]);
      for (int u = 0; u < N; u++) {
        auto &A = tmp[u];
        int v = pack(A, u);
        if (b == 0)
          vals[u] = v;
        else {
          v = min(v, (int)vals[u]);
          squares[u] += v * v;
        }
        A.clear();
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
  vector<int> squares(N);
  int runs = 3; // Split the layouts to limit memory use.
  long long retained = 0;
  auto pos = cin.tellg();
  for (int r = 0; r < runs; r++) {
    cin.seekg(pos);
    assert(cin);
    retained += test(r, runs, squares);
  }
  long long gap = -1000000000000LL;
  for (int i = 0; i < N; i++)
    gap = max(gap, loss[i] + 6000LL * squares[i]);
  cout << retained << " " << N << " "
       << *max_element(squares.begin(), squares.end()) << " " << gap << "\n";
}
