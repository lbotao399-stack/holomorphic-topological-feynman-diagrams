#include "moving.hpp"
#include <bits/stdc++.h>
using Six = array<int, 6>;
struct Forest {
  int sign;
  Key mask;
};
struct Layout {
  int match, wt, m[6];
  Key mask;
  vector<Forest> forest;
};
// For each candidate, s is the union of negative triple positions,
// p the union of positive positions, over reachable admissions.
struct Span {
  int id;
  Key s, p;
  bool operator<(const Span &b) const { return id < b.id; }
};
struct Part {
  vector<int> ids;
};
vector<Layout> layout;
vector<Part> disks;
map<Six, int> matchings;
// The parity of the orientation bits in mask, times the returned
// correction, recovers the sign of a product of six triples.
// A single triple carries the opposite sign with this convention.
int handle(int i, int j, int k, Key &mask) {
  int s = ((i > j) ^ (j > k) ^ (i > k)) ? -1 : 1;
  int a = min(i, min(j, k)), c = max(i, max(j, k)), b = i + j + k - a - c;
  if (c < 8)
    mask ^= Key(1) << number[a][b][c];
  else
    s = -s;
  return s;
}
void input() {
  int d, k, n;
  for (auto &r : pass)
    for (auto &t : r)
      t.set();
  while (cin >> d >> k >> n) {
    Part pt;
    int adj[9] = {};
    int weight = (k + 1) / 2;
    for (int r = 0; r < 13; r++) {
      int i, a, b;
      cin >> i >> a >> b;
      adj[i] |= (1 << a) | (1 << b);
      adj[a] |= (1 << i) | (1 << b);
      adj[b] |= (1 << a) | (1 << i);
      Key u = 0;
      int s = handle(i, a, b, u);
      if (u)
        pass[__builtin_ctzll(u)][s > 0 ? 0 : 1].reset(disks.size());
      else
        assert(s < 0);
    }
    for (int i = 1; i <= 6; i++)
      assert(__builtin_popcount(adj[i]) >= 4);
    vector<Six> mats(n);
    for (auto &w : mats)
      for (auto &i : w)
        cin >> i;
    for (auto &w : mats) {
      int m;
      cin >> m;
      Layout l;
      if (!matchings.count(w)) {
        int r = matchings.size();
        matchings.emplace(w, r);
      }
      l.mask = 0;
      // Boundary edges use bits above the interior mask.
      if (k == 1)
        for (int i = 0; i < 9; i++)
          for (int j = i + 1; j < 9; j++)
            if (adj[i] >> j & 1) {
              int id =
                  (i == 0 || j > 6) ? 32 + i * 2 + (j == 8) : i * 6 + j - 7;
              if (i == 0)
                id = 48 + j;
              l.mask |= Key(1) << id;
            }
      l.match = matchings[w];
      l.wt = weight;
      for (int i = 0; i < 6; i++)
        l.m[i] = adj[i + 1] ^ (1 << w[i]);
      for (int r = 0; r < m; r++) {
        int sg;
        cin >> sg;
        Key u = 0;
        for (int c = 0; c < 6; c++) {
          int a, b, z;
          cin >> a >> b >> z;
          sg *= handle(a, b, z, u);
        }
        l.forest.push_back({sg, u});
      }
      pt.ids.push_back(layout.size());
      layout.push_back(l);
    }
    disks.push_back(pt);
  }
  assert(disks.size() == 10596 && layout.size() == 42708 &&
         matchings.size() == 15);
}
struct Mark {
  Key p, m;
};
Mark msk[512];
int gen[512], cur;
int sig[36][2];
// Lines through two of the nine endpoint positions. Keep the
// current corner B(lambda) on its prescribed side of B(1).
void build(Key key) {
  for (int k = 0; k < 56; k++)
    bits[k] = (key >> k) & 1;
  int u = 0;
  for (int i = 0; i < 9; i++)
    for (int j = i + 1; j < 9; j++) {
      sig[u][0] = sig[u][1] = 0;
      for (int a = 0; a < 9; a++) {
        if (a == i || a == j)
          continue;
        sig[u][orient(i, j, a)] |= 1 << a;
      }
      if (i == 7 || j == 7) {
        if (i != 0)
          sig[u][j == 7 ? false : true] |= 1 << 7;
      }
      u++;
    }
  cur++;
}
Mark bounds(int neighbors, Key sweep, Key pos) {
  if (gen[neighbors] == cur && !(neighbors & 128))
    return msk[neighbors];
  Mark f = {0, 0};
  for (int i = 0; i < 36; i++) {
    f.p |= Key(!(neighbors & sig[i][0])) << i;
    f.m |= Key(!(neighbors & sig[i][1])) << i;
  }
  if (neighbors & 128) {
    // An endpoint positive bit may have been negative at admission.
    for (int i = 1; i <= 6; i++)
      for (int j = i + 1; j <= 6; j++) {
        int id = number[i][j][7], l = 8 * i - i * (i - 1) / 2 + j - i - 1;
        Key bit = Key(1) << l;
        if ((sweep >> id) & 1)
          f.p &= ~bit;
        if (!((pos >> id) & 1) && !(sig[l][1] & (neighbors ^ 128)))
          f.m |= bit;
      }
  } else {
    gen[neighbors] = cur;
    msk[neighbors] = f;
  }
  return f;
}
struct Profile {
  array<Mark, 6> hull;
  Key edges;
};
bool conflict(const Profile &a, const Profile &b) {
  // For a single unmatched mobile neighbour, test an interior flip.
  if (a.edges && b.edges && ((a.edges ^ b.edges) >> 32) == 0 &&
      __builtin_popcountll(a.edges ^ b.edges) == 2)
    return true;
  for (int i = 0; i < 6; i++)
    if ((a.hull[i].p & b.hull[i].m) | (a.hull[i].m & b.hull[i].p))
      return true;
  return false;
}
int pack(vector<Profile> &v) {
  int n = v.size();
  if (n < 2)
    return n;
  vector<int> d(n);
  vector<vector<int>> adj(n);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++)
      if (conflict(v[i], v[j])) {
        d[i]++;
        d[j]++;
        adj[i].push_back(j);
        adj[j].push_back(i);
      }
  auto pop = [&](int i) {
    d[i] = -1;
    for (int j : adj[i])
      if (d[j] > 0)
        d[j]--;
  };
  int z = 0, left = n;
  while (left) {
    int i = -1;
    for (int j = 0; j < n; j++)
      if (d[j] >= 0 && (i < 0 || d[j] < d[i]))
        i = j;
    pop(i);
    z++;
    left--;
    vector<int> live;
    for (int j : adj[i])
      if (d[j] >= 0)
        live.push_back(j);
    while (live.size()) {
      int i = *min_element(live.begin(), live.end(),
                           [&](int a, int b) { return d[a] < d[b]; });
      pop(i);
      left--;
      int w = 0;
      for (int j : live)
        if (i != j && conflict(v[i], v[j]))
          live[w++] = j;
      live.resize(w);
    }
  }
  return z;
}
using Scores = long long;
unordered_map<Key, Scores> scores;
unordered_map<Key, vector<Span>> sets;
long long N = 0, D = 0;
void score(Key key) {
  // Within this base pattern each possible earlier state lies on
  // a path obtained by clearing extension bits one at a time.
  Key base = key;
  for (auto [i, j, k] : extension)
    base &= ~(Key(1) << number[i][j][k]);
  static Key old = ~Key(0);
  if (old != base) {
    sets.clear();
    old = base;
  }
  static Disks avail;
  avail.reset();
  for (int i = 0; i < disks.size(); i++)
    avail.set(i);
  for (int i = 0; i < 56; i++)
    avail &= pass[i][key >> i & 1];
  vector<Span> tmp;
  for (int i = avail._Find_first(); i < disks.size(); i = avail._Find_next(i)) {
    for (int l : disks[i].ids) {
      for (auto [sign, ms] : layout[l].forest)
        if ((__builtin_parityll(ms & key) ? -1 : 1) * sign > 0) {
          tmp.push_back({l, ~key, key});
          break;
        }
    }
  }
  for (auto [i, j, k] : extension)
    if (i && (key >> number[i][j][k] & 1)) {
      auto it = sets.find(key ^ (Key(1) << number[i][j][k]));
      if (it == sets.end())
        continue;
      vector<Span> v;
      auto a = tmp.begin(), b = it->second.begin();
      while (a != tmp.end() || b != it->second.end()) {
        if (b == it->second.end() || (a != tmp.end() && a->id < b->id))
          v.push_back(*a++);
        else {
          int id = b->id;
          Key s = b->s, p = b->p;
          if (a != tmp.end() && a->id == id) {
            s |= a->s;
            p |= a->p;
            a++;
          }
          b++;
          v.push_back({id, s, p});
        }
      }
      tmp.swap(v);
    }
  build(key);
  vector<Profile> r[15];
  for (auto [id, s, pos] : tmp) {
    auto &l = layout[id];
    Profile p;
    p.edges = l.mask;
    for (int i = 0; i < 6; i++)
      p.hull[i] = bounds(l.m[i], s, pos);
    for (int k = 0; k < l.wt; k++)
      r[l.match].push_back(p);
  }
  auto &sc = scores[key];
  for (auto &v : r) {
    long long f = pack(v);
    sc += f * f;
  }
  N++;
  D += tmp.size();
  sets.emplace(key, move(tmp));
}
int main() {
  orientations();
  for (int &v : area)
    cin >> v;
  assert(cin);
  input();
  Key ext = 0;
  for (auto [i, j, k] : extension)
    ext |= Key(1) << number[i][j][k];
  vector<Key> order;
  for (auto &u : states)
    order.push_back(u.first);
  sort(order.begin(), order.end(), [&](Key a, Key b) {
    return (a & ~ext) == (b & ~ext) ? a < b : (a & ~ext) < (b & ~ext);
  });
  for (auto &e : order)
    score(e);

  long long gap = LLONG_MIN, maximum = 0;
  int orbits = 0;
  for (auto &[key, val] : scores) {
    maximum = max(maximum, val);
    for (int j = 0; j < 56; j++)
      bits[j] = key >> j & 1;
    array<int, 3> v{0, 7, 8};
    long long cost = 0;
    bool ok = true;
    do {
      auto w = change(v[0], v[1], v[2]);
      if (w < key) {
        ok = false;
        break;
      }
      cost += scores.at(w);
    } while (next_permutation(v.begin(), v.end()));
    if (ok) {
      orbits++;
      gap = max(gap, 1000 * cost - 6 * bonus());
    }
  }
  cout << N << " " << D << " " << maximum << " " << orbits << " " << gap
       << "\n";
}
