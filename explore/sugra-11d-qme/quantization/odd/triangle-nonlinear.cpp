// Formal triangle, two exterior factors. See triangle-nonlinear.md.
// Each profile block fixes signed multiplicities separately for every
// horizontal power on every axis. D and translation preserve these blocks.
// A, B and C can join them, so their projected rows must be global.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>
using namespace std;
static constexpr int P = 1009;
static bool preserve;
using Col = map<int, int>;
static int inverse[P];
struct Solver {
  using Sparse = vector<pair<int, int>>;
  vector<Sparse> basis;
  vector<long long> col;
  int rank = 0;
  Solver(int n) : basis(n), col(n) { assert(n < 1000000); }
  void add(const Col &c) {
    if (c.empty())
      return;
    int hi = c.rbegin()->first;
    for (auto [i, v] : c)
      col[i] = v;
    for (int l = c.begin()->first; l <= hi; ++l) {
      int v = (col[l] % P + P) % P;
      col[l] = 0;
      if (!v)
        continue;
      auto &row = basis[l];
      if (row.empty()) {
        row.emplace_back(l, 1);
        for (int i = l + 1; i <= hi; ++i) {
          int val = col[i] % P;
          if (val)
            row.emplace_back(i, val * inverse[v] % P);
          col[i] = 0;
        }
        ++rank;
        return;
      }
      hi = max(hi, row.back().first);
      for (int i = 1; i < (int)row.size(); ++i)
        col[row[i].first] -= v * row[i].second;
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
static map<Profile, Spaces> blocks;
static constexpr int C = 5, K = 8;
static int balance;
// Form labels use (axis, total potential degree, horizontal power).
// H is fixed, hence the powers of all three pure-cube coefficients are fixed.
static void register_word(Word &g, Word &v) {
  Profile F{};
  int h[3]{};
  for (int a : v) {
    const auto &b = formLetters[a];
    h[b.i] += b.u;
    F[b.i][b.b] += b.n < 3 ? -1 : 1;
  }
  int mx = balance;
  if (max({h[0], h[1], h[2]}) > mx)
    return;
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
  blocks[F][g.size()].push_back(u);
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
  if (!preserve)
    for (int a = 0; a < (int)v.size(); ++a) {
      auto [i, n, b, c, z, d] = formLetters[v[a]];
      if (n < 3 || b > 2)
        continue;
      for (int f = 0; f < (int)v.size(); ++f) {
        auto h = formLetters[v[f]];
        if (h.n >= 3 || h.i != i || h.b != b)
          continue;
        int k = n - h.n;
        auto word = v;
        word.erase(max(a, f), 1);
        word.erase(min(a, f), 1);
        for (int l = 0; l < 2; ++l) {
          int val = (i == l) - (i == 2);
          if (val) {
            assert(G[0][k][l] != 0);
            add(out, Word(1, G[0][k][l]) + g, word, -val * b);
          }
        }
      }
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
  if (preserve)
    return out;
  for (int j = 0; j < (int)v.size(); ++j) {
    auto a = formLetters[v[j]];
    Word w = v;
    if (a.n >= 3) {
      int u = W[a.i][a.n + 1][a.b];
      assert(u);
      w[j] = u;
      add(out, g, w, a.n + 1 - a.b);
    }
    if (a.n == 2 && a.b == 1) {
      w[j] = W[a.i][1][1];
      add(out, g, w, -1);
    }
  }
  for (int j = 0; j < (int)g.size(); ++j) {
    auto a = gs[g[j]];
    if (a.d < 0)
      continue;
    auto s = g;
    int u = G[a.m][a.k + 1][a.d];
    assert(u);
    s[j] = u;
    add(out, s, v, a.k + 1);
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
using Counts = array<long long, 8>;
static Counts calculate(Spaces &A, const Profile &F) {
  Counts total{};
  int rem[2]{}, ranks[2]{};
  for (auto &a : A) {
    vector<pair<int, Word>> w;
    for (auto &u : a) {
      int m = 0, start = u.find(char(0)) + 1;
      for (int r = start; r < (int)u.size(); ++r)
        m += formLetters[u[r]].n < 3;
      w.emplace_back(m, u);
    }
    sort(w.begin(), w.end(), greater<>());
    for (int j = 0; j < (int)a.size(); ++j)
      a[j] = std::move(w[j].second);
  }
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
      S.add(c);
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
  return total;
}
static pair<int, Word> canonical(Word v) {
  Profile F{};
  for (int h : v) {
    auto x = formLetters[h];
    F[x.i][x.b] += x.n < 3 ? -1 : 1;
  }
  int s = 1;
  for (int l = 1; l < 3; ++l)
    for (int j = l; j > 0 && F[j] < F[j - 1]; --j) {
      swap(F[j], F[j - 1]);
      s = -s;
      for (char &c : v) {
        auto x = formLetters[c];
        if (x.i == j)
          c = W[j - 1][x.n][x.b];
        else if (x.i == j - 1)
          c = W[j][x.n][x.b];
      }
    }
  sort(v.begin(), v.end());
  return {s, Word(1, G[1][0][2]) + Word(1, 0) + v};
}
// Quadratic Y_1 action. The only low output is (3/2) f t in
// the y^2 slot, where both factors multiply as negative derivatives.
static Vec second(Word u) {
  Vec out;
  auto emit = [&](Word v, int c) {
    auto [s, w] = canonical(v);
    out[w] = (out[w] + s * c) % P;
  };
  Word v = u.substr(1);
  if (!preserve)
    for (int i = 0; i < 3; ++i) {
      Word r = v;
      auto a = find(r.begin(), r.end(), W[i][1][1]);
      if (a == r.end())
        continue;
      int f = count(r.begin(), r.end(), *a);
      r.erase(a);
      auto b = find(r.begin(), r.end(), W[i][2][1]);
      if (b == r.end())
        continue;
      int t = count(r.begin(), r.end(), *b);
      r.erase(b);
      r.push_back(W[i][2][2]);
      emit(r, f * t * 3 * inverse[2]);
    }
  for (int j = 0; j < (int)v.size(); ++j) {
    auto [i, n, b, c, z, d] = formLetters[v[j]];
    if (n < 3 || b < 2)
      continue;
    for (int a = 1; a < b; ++a)
      for (int r = a; r <= n - (b - a); ++r) {
        int s = n + 1 - r, l = b - a;
        if (preserve && (r < 3 || s < 3))
          continue;
        int coeff = (s - l) * (2 * l + a) * inverse[2 * l];
        Word h = v;
        h.erase(j, 1);
        for (auto [N, B] : {pair{r, a}, pair{s, l}}) {
          int tag = W[i][N][B];
          if (N >= 3)
            h.push_back(tag);
          else {
            auto it = find(h.begin(), h.end(), tag);
            if (it == h.end()) {
              coeff = 0;
              break;
            }
            coeff = -coeff * count(h.begin(), h.end(), tag) % P;
            h.erase(it);
          }
        }
        if (coeff)
          emit(h, coeff);
      }
  }
  return out;
}

// Cubic Y_2 action. The output has scalar cost zero, so all surviving
// regular letters, including each new multiplicand, have degree three.
static Vec third(Word u) {
  Vec out;
  Word v = u.substr(1);
  for (int j = 0; j < (int)v.size(); ++j) {
    auto [i, n, b, c, z, d] = formLetters[v[j]];
    if (n < 3 || b < 3)
      continue;
    for (int a = 1; a < b; ++a)
      for (int l = 1; l < b - a; ++l) {
        int p = b - a - l;
        for (int r = a; r <= 3; ++r)
          for (int s = l + 1; s <= 3; ++s) {
            int t = n + 1 - r - s;
            if (t < p || t > 3)
              continue;
            if (preserve && (r < 3 || s < 3 || t < 3))
              continue;
            int coeff = (s - l) * (2 * l + a) * inverse[2 * l] % P;
            coeff = coeff * (2 * (a + l) + p) * inverse[2 * (a + l)] % P;
            Word h = v;
            h.erase(j, 1);
            for (auto [N, B] : {pair{r, a}, pair{s, l}, pair{t, p}}) {
              int tag = W[i][N][B];
              assert(tag);
              if (N >= 3)
                h.push_back(tag);
              else {
                auto it = find(h.begin(), h.end(), tag);
                if (it == h.end()) {
                  coeff = 0;
                  break;
                }
                coeff = -coeff * count(h.begin(), h.end(), tag) % P;
                h.erase(it);
              }
            }
            if (coeff) {
              for (int a : h)
                assert(formLetters[a].n == 3);
              auto [sign, w] = canonical(h);
              w[0] = G[2][0][2];
              out[w] = (out[w] + sign * coeff) % P;
            }
          }
      }
  }
  return out;
}
// Eliminate the local angular rows first, retaining the global A,C tails.
// Return the rank gain beyond the first differential.
static int action(bool includeC) {
  map<Word, int> idx;
  for (int l = 1; l <= 1 + includeC; ++l)
    for (auto &[key, A] : blocks)
      for (auto &u : A[1])
        if (u[0] == G[l][0][2]) {
          int n = idx.size();
          idx[u] = n;
        }
  int n = idx.size();
  Solver S(n);
  auto feed = [&](const Vec &v) {
    Col a;
    for (auto &[w, c] : v)
      if (c)
        a[idx.at(w)] += c;
    S.add(a);
  };
  for (auto &[u, i] : idx)
    feed(translation(u));
  for (auto &[key, A] : blocks)
    for (auto &u : A[1])
      if (idx.count(u)) {
        for (int a = 0; a < 2; ++a)
          if (key[a] == key[a + 1])
            feed(transposition(u, a));
      }
  int start = S.rank;
  for (auto &[key, A] : blocks) {
    if (A[0].empty())
      continue;
    map<Word, int> I;
    int m = 0;
    for (auto &u : A[1]) {
      assert(gs[u[0]].m == 0);
      I[u] = m++;
    }
    Solver R(m + n);
    auto input = [&](const Vec &z, const Vec &y) {
      Col a;
      for (auto &[w, c] : z)
        if (c)
          a[I.at(w)] += c;
      for (auto &[w, c] : y)
        if (c)
          a[m + idx.at(w)] += c;
      R.add(a);
    };
    for (auto &u : A[1])
      input(translation(u), {});
    for (auto &u : A[1])
      for (int a = 0; a < 2; ++a)
        if (key[a] == key[a + 1])
          input(transposition(u, a), {});
    for (auto &u : A[0]) {
      auto y = second(u);
      if (includeC)
        y.merge(third(u));
      input(D(u), y);
    }
    for (int i = m; i < m + n; ++i)
      if (!R.basis[i].empty()) {
        Col a;
        for (auto [j, c] : R.basis[i])
          a[j - m] = c;
        S.add(a);
      }
  }
  return S.rank - start;
}

// Project the correction onto the Y_1 wedge L_{1,0} summand.
static Vec outD(Word u) {
  Vec out;
  auto ghost = gs[u[0]];
  if (ghost.m != 1 || ghost.k != 0)
    return out;
  Word v = u.substr(2);
  auto emit = [&](Word h, int i, int c) {
    if (!c)
      return;
    for (char a : h)
      if (formLetters[a].n != 3)
        return;
    Profile F{};
    for (int a : h) {
      auto x = formLetters[a];
      F[x.i][x.b]++;
    }
    int sign = 1;
    int perm[3] = {0, 1, 2};
    for (int l = 1; l < 3; ++l)
      for (int j = l; j > 0 && F[j] < F[j - 1]; --j) {
        swap(F[j], F[j - 1]);
        sign = -sign;
        for (int t = 0; t < 3; t++) {
          if (perm[t] == j)
            perm[t]--;
          else if (perm[t] == j - 1)
            perm[t]++;
        }
      }
    for (auto &a : h) {
      auto x = formLetters[a];
      a = W[perm[x.i]][x.n][x.b];
    }
    sort(h.begin(), h.end());
    int coord = perm[ghost.d < 0 ? i : ghost.d];
    for (int j = 0; j < 2; ++j) {
      int a = (coord == j) - (coord == 2);
      if (!a)
        continue;
      auto g = Word(1, G[1][0][2]) + Word(1, G[1][0][j]) + Word(1, 0) + h;
      out[g] = (out[g] + sign * a * c) % P;
    }
  };
  for (int j = 0; j < (int)v.size(); ++j) {
    auto [i, n, b, c, z, d] = formLetters[v[j]];
    if (n < 3 || b < 2)
      continue;
    int N = n + (ghost.d >= 0);
    for (int a = 1; a < b; ++a)
      for (int r = a; r <= N - (b - a); ++r) {
        int s = N - r, l = b - a;
        if (preserve && (r < 3 || s < 3))
          continue;
        if (r > 3 || s > 3)
          continue;
        int coeff = ghost.d < 0 ? -3 * l * inverse[2]
                                : (s - l) * (2 * l + a) * inverse[2 * l];
        Word h = v;
        h.erase(j, 1);
        for (auto [N, B] : {pair{r, a}, pair{s, l}}) {
          int tag = W[i][N][B];
          if (N >= 3)
            h.push_back(tag);
          else {
            auto it = find(h.begin(), h.end(), tag);
            if (it == h.end()) {
              coeff = 0;
              break;
            }
            coeff = -coeff * count(h.begin(), h.end(), tag) % P;
            h.erase(it);
          }
        }
        if (coeff)
          emit(h, i, coeff);
      }
  }
  return out;
}
static int second_out() {
  map<Word, int> idx;
  for (auto &[key, A] : blocks)
    for (auto &u : A[2])
      if (u[0] == G[1][0][2] && gs[u[1]].m == 1) {
        int n = idx.size();
        idx[u] = n;
      }
  int n = idx.size();
  Solver S(n);
  auto feed = [&](const Vec &v) {
    Col a;
    for (auto &[w, c] : v)
      if (c)
        a[idx.at(w)] += c;
    S.add(a);
  };
  for (auto &[key, A] : blocks)
    for (auto &u : A[2])
      if (idx.count(u)) {
        for (int a = 0; a < 2; ++a)
          if (key[a] == key[a + 1])
            feed(transposition(u, a));
      }
  int start = S.rank;
  for (auto &[key, A] : blocks) {
    if (A[1].empty() || gs[A[1][0][0]].m != 1)
      continue;
    map<Word, int> I;
    int m = 0;
    for (auto &u : A[2]) {
      assert(gs[u[0]].m + gs[u[1]].m == 1);
      I[u] = m++;
    }
    Solver R(m + n);
    auto input = [&](const Vec &z, const Vec &y) {
      Col a;
      for (auto &[w, c] : z)
        if (c)
          a[I.at(w)] += c;
      for (auto &[w, c] : y)
        if (c)
          a[m + idx.at(w)] += c;
      R.add(a);
    };
    for (auto &u : A[2])
      input(translation(u), {});
    for (auto &u : A[2])
      for (int a = 0; a < 2; ++a)
        if (key[a] == key[a + 1])
          input(transposition(u, a), {});
    for (auto &u : A[1])
      input(D(u), outD(u));
    for (int i = m; i < m + n; ++i)
      if (!R.basis[i].empty()) {
        Col a;
        for (auto [j, c] : R.basis[i])
          a[j - m] = c;
        S.add(a);
      }
  }
  return S.rank - start;
}

static void run() {
  blocks.clear();
  for (int n = 0; n <= 2; ++n) {
    Word g;
    exterior(g, 1, C, K, n);
  }
  array<Counts, 3> levels{};
  for (auto &[f, A] : blocks) {
    if (A[1].empty())
      continue;
    auto row = calculate(A, f);
    int q = 0;
    for (const auto &x : f)
      for (int v : x)
        q += v;
    int level = q - balance - 1;
    assert(0 <= level && level <= 2);
    for (auto &u : A[1])
      assert(gs[u[0]].m == level);
    for (int j = 0; j < (int)row.size(); ++j)
      levels[level][j] += row[j];
  }
  const auto &zero = levels[0], &one = levels[1], &two = levels[2];
  int extra = second_out(), quadratic = action(false),
      cubic = action(true) - quadratic;
  assert(zero[2] == zero[3] + zero[7]);
  assert(one[3] == 0 && one[2] == one[7] + extra + quadratic);
  assert(two[3] == 0 && two[7] == 0 && two[2] == cubic);
  cout << balance << ' ' << (preserve ? "graded" : "full") << ' ' << zero[2]
       << ' ' << zero[3] << ' ' << zero[7] << ' ' << one[2] << ' ' << one[7]
       << ' ' << extra << ' ' << quadratic << ' ' << two[2] << ' ' << cubic
       << endl;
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
  cout << "H mode dim0 in0 out0 dim1 out1 extra quadratic dim2 cubic" << endl;
  for (balance = -2; balance <= 36; ++balance) {
    preserve = balance >= 13;
    run();
  }
}
