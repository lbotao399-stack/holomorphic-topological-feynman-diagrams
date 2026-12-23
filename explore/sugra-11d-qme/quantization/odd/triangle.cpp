#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
static constexpr int P = 1009;
using Col = map<int, int>;
static int inverse[P];
struct Solver {
  vector<Col> basis;
  int rank = 0;
  Solver(int n) : basis(n) {}
  void add(Col c) {
    while (!c.empty()) {
      int l = c.begin()->first;
      int v = (c.begin()->second % P + P) % P;
      if (!v) {
        c.erase(c.begin());
        continue;
      }
      if (basis[l].empty()) {
        for (auto [i, j] : c)
          if (j % P)
            basis[l][i] = j % P * inverse[v] % P;
        ++rank;
        return;
      }
      for (auto [i, j] : basis[l])
        c[i] = (c[i] - v * j) % P;
    }
  }
};
struct Ghost {
  int m, k, d, cost, z;
};
struct Letter {
  int i, n, b, cost, z, u;
};
static vector<Ghost> gs;
static vector<Letter> formLetters;
static int G[6][16][3], W[3][16][16];
using Word = std::string;
using Profile = array<array<int, 14>, 3>;
using Spaces = array<vector<Word>, 3>;
static map<pair<int, Profile>, Spaces> blocks;
static int C, K, t;
// Form labels use (axis, total potential degree, horizontal power).
// Sort the three axis profiles. A common product of the three cubic
// coefficients is zero, so balancing determines their powers uniquely.
static void register_word(Word &g, Word &v) {
  Profile F{};
  int pole = 0;
  int h[3]{};
  for (int a : v) {
    const auto &b = formLetters[a];
    h[b.i] += b.u;
    pole += b.n < 3;
    F[b.i][b.b] += b.n < 3 ? -1 : 1;
  }
  int mx = max({h[0], h[1], h[2]});
  for (int i = 0; i < 3; ++i) {
    if ((mx - h[i]) % 3)
      return;
    F[i][3] += (mx - h[i]) / 3;
    if (i > 0 && F[i - 1] > F[i])
      return;
  }
  auto u = g;
  u.push_back(0);
  u += v;
  for (int i = 0; i < 3; ++i)
    u.append((mx - h[i]) / 3, W[i][3][3]);
  sort(u.begin() + g.size() + 1, u.end());
  blocks[{pole, F}][g.size() - t + 1].push_back(u);
}
static void params(Word &g, Word &v, int j, int z) {
  if (z < 0)
    return;
  if (j == 6) {
    if (!z)
      register_word(g, v);
    return;
  }
  int s = j % 2 + 1;
  for (int a = 0; a <= z; a += s) {
    params(g, v, j + 1, z - a);
    v.push_back(W[j / 2][3][3 - s]);
  }
  v.resize(v.size() - 1 - z / s);
}
static void ordinary(Word &g, Word &v, int j, int c, int z) {
  if (!c) {
    params(g, v, 0, z);
    return;
  }
  for (int i = j; i < int(formLetters.size()); ++i) {
    const auto &b = formLetters[i];
    if (!b.cost || b.cost > c || z - b.z - b.cost + c < 0)
      continue;
    if (b.n > c + 3)
      continue;
    v.push_back(i);
    ordinary(g, v, i, c - b.cost, z - b.z);
    v.pop_back();
  }
}
static void exterior(Word &g, int j, int c, int z, int n) {
  if (!n) {
    Word v;
    ordinary(g, v, 1, c, z);
    return;
  }
  for (int i = j; i < int(gs.size()); ++i) {
    const auto &b = gs[i];
    if (b.cost > c - n + 1)
      continue;
    g.push_back(i);
    exterior(g, i + 1, c - b.cost, z - b.z, n - 1);
    g.pop_back();
  }
}
using Vec = map<Word, int>;
static void add(Vec &out, Word g, Word v, int c) {
  for (int j = 1; j < (int)g.size(); ++j) {
    for (int i = j; i > 0 && g[i] < g[i - 1]; --i) {
      swap(g[i], g[i - 1]);
      c = -c;
    }
  }
  if (adjacent_find(g.begin(), g.end()) != g.end())
    return;
  for (int j = 0; j < 3; ++j)
    if (find(v.begin(), v.end(), W[j][3][3]) == v.end())
      goto survives;
  return;
survives:
  sort(v.begin(), v.end());
  g.push_back(0);
  g += v;
  int &a = out[g];
  a += c;
  if (!a)
    out.erase(g);
}
// Common opposite Chevalley-Eilenberg sign. The dual low variables
// have the opposite coefficient to the regular potential coordinates.
static Vec D(Word u) {
  Vec out;
  int j = u.find(char(0));
  Word g = u.substr(0, j), v = u.substr(j + 1);
  for (int a = 0; a < (int)v.size(); ++a) {
    int h = v[a];
    auto [i, n, b, c, z, d] = formLetters[h];
    auto shift = [&](int k, int rep, int scale) {
      v[a] = rep;
      for (int l = 0; l < 2; ++l) {
        int val = (i == l) - (i == 2);
        if (val)
          add(out, Word(1, G[0][k][l]) + g, v, val * scale);
      }
      v[a] = h;
    };
    if (n == 1)
      shift(1, W[i][2][1], -1);
    if (n >= 3)
      for (int k = 1; k <= n - max(b, 3); ++k)
        shift(k, W[i][n - k][b], b);
  }
  for (int i = 0; i < j; ++i) {
    auto [m, k, d, c, z] = gs[g[i]];
    if (d < 0)
      continue;
    for (int p = 1; p <= m; ++p) {
      Word h = Word(1, G[p][0][2]) + Word(1, G[m - p][k + 1][d]) +
               g.substr(0, i) + g.substr(i + 1);
      add(out, h, v, (i % 2 ? -1 : 1) * (k + 1));
    }
  }
  return out;
}
// Every multiple of the translation equation has a distinct term
// with the selected pair N_0 r_0.
static Vec translation(Word u) {
  int j = u.find(char(0));
  Word g = u.substr(0, j), v = u.substr(j + 1);
  Vec out;
  for (int n = 2; n <= 3; ++n) {
    auto it = find(v.begin(), v.end(), W[0][n][2]);
    if (it == v.end())
      return out;
    v.erase(it);
  }
  for (int i = 0; i < 3; ++i)
    for (int b = 1; b <= 2; ++b) {
      add(out, g, v + Word(1, W[i][2][b]) + Word(1, W[i][3][b]), 3 - b);
    }
  return out;
}
// Negative sign on the residue line. The third current coordinate
// is the negative sum of the other two.
static Vec transposition(Word u, int a) {
  auto P = [&](int k) { return k == a ? a + 1 : k == a + 1 ? a : k; };
  int j = u.find(char(0));
  Word g = u.substr(0, j), v = u.substr(j + 1);
  Vec out;
  for (auto &w : v) {
    auto b = formLetters[w];
    w = W[P(b.i)][b.n][b.b];
  }
  vector<pair<int, Word>> leaves{{-1, {}}};
  for (int i = 0; i < j; ++i) {
    auto [m, k, d, c, z] = gs[g[i]];
    if (d < 0) {
      for (auto &a : leaves)
        a.second.push_back(g[i]);
      continue;
    }
    if (P(d) != 2) {
      for (auto &a : leaves)
        a.second.push_back(G[m][k][P(d)]);
      continue;
    }
    int n = leaves.size();
    for (int h = 0; h < n; ++h) {
      leaves[h].first *= -1;
      leaves.push_back(leaves[h]);
      leaves[h].second.push_back(G[m][k][0]);
      leaves[n + h].second.push_back(G[m][k][1]);
    }
  }
  for (auto &a : leaves)
    add(out, a.second, v, a.first);
  out[u]--;
  return out;
}
using Counts = array<long long, 11>;
static Counts calculate(Spaces &A, const Profile &F) {
  Counts total{};
  int rem[2]{}, ranks[2]{};
  for (int j = 1; j <= 2; ++j) {
    auto &target = A[j];
    int n = target.size();
    Solver S(n);
    map<Word, int> index;
    for (auto &w : target) {
      int a = index.size();
      bool inserted = index.emplace(w, a).second;
      assert(inserted);
    }
    auto feed = [&](const Vec &v) {
      Col c;
      for (auto &[u, h] : v)
        if (h)
          c[index.at(u)] += h;
      S.add(std::move(c));
    };
    for (auto &u : target)
      feed(translation(u));
    total[(j - 1) * 4] += n;
    total[(j - 1) * 4 + 1] += n - S.rank;
    for (int h = 0; h < 2; ++h)
      if (F[h] == F[h + 1])
        for (auto &u : target)
          feed(transposition(u, h));
    rem[j - 1] = n - S.rank;
    total[(j - 1) * 4 + 2] += n - S.rank;
    int pre = S.rank;
    for (auto &u : A[j - 1]) {
      auto col = D(u);
      if (j == 1) {
        Vec prod;
        for (auto [w, v] : col)
          for (auto [b, h] : D(w))
            prod[b] += v * h;
        for (auto &[w, v] : prod)
          assert(!v);
      }
      feed(col);
    }
    ranks[j - 1] = S.rank - pre;
    total[(j - 1) * 4 + 3] += ranks[j - 1];
  }
  int r = rem[0] - ranks[0] - ranks[1];
  assert(r >= 0);
  total[8] = r;
  total[9] = (r != 0);
  total[10] = 1;
  return total;
}
void run(int a, int b, int d) {
  C = a;
  K = b;
  t = d;
  blocks.clear();
  for (int n = t - 1; n <= t + 1; ++n) {
    Word g;
    exterior(g, 1, C, K, n);
  }
  cout << "sector " << C << " " << K << " " << t << " blocks " << blocks.size()
       << endl;
  Counts total{};
  map<pair<int, int>, Counts> cas;
  long long raw = 0, translated = 0;
  for (auto &[f, A] : blocks) {
    if (A[1].empty())
      continue;
    auto row = calculate(A, f.second);
    const auto &u = f.second;
    int copies = (u[0] == u[2]) ? 1 : ((u[0] == u[1] || u[1] == u[2]) ? 3 : 6);
    raw += row[0] * copies;
    translated += row[1] * copies;
    int q = 0;
    for (const auto &x : f.second)
      for (int v : x)
        q += v;
    for (int j = 0; j < (int)total.size(); ++j) {
      total[j] += row[j];
      cas[{f.first, q}][j] += row[j];
    }
  }
  for (auto &[k, row] : cas)
    if (row[8]) {
      cout << "pole and length " << k.first << " " << k.second << " :";
      for (auto v : row)
        cout << " " << v;
      cout << endl;
    }
  cout << "before permutations " << raw << " " << translated << endl;
  cout << "total";
  for (auto v : total)
    cout << " " << v;
  cout << endl;
}
int main() {
  inverse[1] = 1;
  for (int j = 2; j < P; ++j)
    inverse[j] = P - (P / j) * inverse[P % j] % P;
  gs.push_back({});
  formLetters.push_back({});
  for (int c = 1; c <= 6; ++c) {
    for (int m = 0; 3 * m <= c; ++m)
      for (int d = 0; d < 2; ++d) {
        int k = c - 3 * m;
        G[m][k][d] = gs.size();
        gs.push_back({m, k, d, c, k});
      }
    if (c % 3 == 2) {
      int m = (c + 1) / 3;
      G[m][0][2] = gs.size();
      gs.push_back({m, 0, -1, c, -1});
    }
  }
  for (int i = 0; i < 3; ++i)
    for (int n = 1; n <= 8; ++n)
      for (int b = 1; b <= n; ++b) {
        W[i][n][b] = formLetters.size();
        formLetters.push_back(
            {i, n, b, abs(n - 3), n >= 3 ? n - b : b - n, n >= 3 ? b : -b});
      }
  assert(formLetters.size() < 128 && gs.size() < 128);
  run(10, 10, 5);
  run(5, 8, 1);
}
