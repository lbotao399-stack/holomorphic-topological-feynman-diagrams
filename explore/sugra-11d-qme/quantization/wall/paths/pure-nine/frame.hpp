// Four active momenta for the odd restriction at determinant order nine.
#pragma once
#include "../eight-transport/residual.hpp"
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <string>

static_assert(2 <= K && K <= 4 && 0 <= TYPE && TYPE <= 2);
#ifdef FOUR_FORM_MARK
// Complete fourth traces are symmetric vector jets, including constants.
static_assert(K == 3 && TYPE == 1 &&
              (FOUR_FORM_MARK == 0 || FOUR_FORM_MARK == 2 || FOUR_FORM_MARK == 3));
constexpr bool symmetric_rows = true, upper_pair = FOUR_FORM_MARK == 3;
constexpr int p0 = FOUR_FORM_MARK == 0 ? 0 : 1;
#else
constexpr bool symmetric_rows = false, upper_pair = false;
constexpr int p0 = TYPE == 0 ? 3 : TYPE == 1 ? 2 : 0;
#endif
#ifdef SINGLE_ACTIVE_DOUBLE
static_assert(K == 2 || K == 3);
constexpr bool passive = true;
constexpr int n = 0, pot = 0;
#elif defined(FOUR_FORM_MARK)
constexpr int n = upper_pair ? 5 : 6, pot = FOUR_FORM_MARK == 0 ? 2 : 1;
constexpr bool passive = false;
#elif defined(TWO_PASSIVE_CURRENTS)
// The order-ten application freezes both two-form arguments.
static_assert(K == 3 && TYPE == 1);
constexpr int n = 8, pot = 2;
constexpr bool passive = true;
#else
constexpr bool passive = false;
constexpr int n = TYPE == 2 ? 6 : 7;
constexpr int pot = (TYPE == 0 ? 3 : 4) - K;
#endif
constexpr int nv = 4 - pot;
static_assert(pot >= 0 && pot <= 2 && nv >= 2);
using Q = array<int, 3>;
using C = array<int, 4>;
using Perm = array<int, 5>;
using Aux = array<int, 6>;
using Fp = array<int, 4>;
using Quads = array<Q, K + 1>;
constexpr int max_ch = 10;
#ifdef SINGLE_ACTIVE_DOUBLE
constexpr bool single_row = true;
constexpr int min_charge = 2;
#else
constexpr bool single_row = K == 4;
constexpr int min_charge = K + 1;
#endif

struct Frame {
  Fp f{};
  Aux a{};
};
struct Data : Frame {
  Quads q{};
  C c{};
};
vector<Q> qb;
vector<C> cb;
int qid[5][5][5], cid[5][5][5][5], pid[5][5], aid[10][10][10], mid[5][5][5];
vector<int> qw, cw;
vector<Aux> aux;
vector<pair<Perm, int>> permutations;

// Enumerate the monomials retained after solving the divergence equations.
void init() {
  for (int i = 1; i < P; i++)
    inv[i] = i == 1 ? 1 : P - P / i * inv[P % i] % P;
  for (int w = 2; w >= -1; w--)
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        for (int k = j; k < 5; k++) {
          if (i == j && i == k) {
            qid[i][j][k] = -1;
            continue;
          }
          if ((j == 4) + (k == 4) - (i == 4) != w)
            continue;
          qid[i][j][k] = qid[i][k][j] = qb.size();
          qb.push_back({i, j, k});
          qw.push_back(w);
        }
  for (int w = 3; w >= -1; w--)
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        for (int k = j; k < 5; k++)
          for (int l = k; l < 5; l++) {
            if ((j == 4) + (k == 4) + (l == 4) - (i == 4) != w)
              continue;
            bool bad = i == j && i == k;
            Q p = {j, k, l};
            do {
              cid[i][p[0]][p[1]][p[2]] = bad ? -1 : static_cast<int>(cb.size());
            } while (next_permutation(p.begin(), p.end()));
            if (!bad) {
              cb.push_back({i, j, k, l});
              cw.push_back(w);
            }
          }
  assert(qb.size() == 70 && cb.size() == 160);
#if K == 4 || defined(SINGLE_ACTIVE_DOUBLE)
  permutations.emplace_back(Perm{0, 1, 2, 3, 4}, 1);
}
int d, sym;
int basekey(const Frame &t, int &) {
  if (t.f[3] == 3)
    return -1;
  return t.a[0] * 4 + t.f[3] - (t.f[3] == 4);
}
int charge(const Frame &t) { return d + t.a[0] + (t.f[3] == 4); }
Frame permute(const Frame &t, const Perm &) { return t; }
vector<Frame> frames[max_ch + 1], sub[max_ch + 1];
void bases() {
  aux.push_back(Aux{});
  for (int h = 0; h <= sym; h++)
    for (int i : {0, 1, 2, 4}) {
      Frame t{};
      t.f[3] = i;
      t.a[0] = h;
      if (charge(t) <= max_ch) {
        frames[charge(t)].push_back(t);
        sub[charge(t)].push_back(t);
      }
    }
}
#else
  vector<pair<int, int>> p;
  for (int i = 0; i < 5; i++)
    for (int j = i + 1; j < 5; j++) {
      p.emplace_back(i, j);
      pid[i][j] = p.size();
      pid[j][i] = -int(p.size());
    }
  if constexpr (TYPE == 2) {
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        for (int k = j; k < 5; k++) {
          mid[i][j][k] = mid[i][k][j] = aux.size();
          aux.push_back({i, j, k});
        }
  } else if constexpr (p0 == 0) {
    aux.push_back(Aux{});
  } else {
    for (int i = 0; i < 10; i++)
      for (int j = p0 == 1 ? 0 : i; j < (p0 == 1 ? 1 : 10); j++)
        for (int k = p0 == 3 ? j : 0; k < (p0 == 3 ? 10 : 1); k++) {
          aid[i][j][k] = aux.size();
          aux.push_back({p[i].first, p[i].second, p[j].first, p[j].second,
                         p[k].first, p[k].second});
        }
  }
  Perm per = {0, 1, 2, 3, 4};
  do {
    int s = 1;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < i; j++)
        if (per[i] < per[j]) {
          if (n % 2)
            s = -s;
          if (i < nv && !symmetric_rows)
            s = -s;
        }
    permutations.emplace_back(per, s);
  } while (next_permutation(per.begin() + nv, per.begin() + 4) ||
           next_permutation(per.begin(), per.begin() + nv));
}
int basekey(const Frame &t, int &s) {
  int k = 0;
  for (int i = 0; i < 4; i++) {
    if (t.f[i] == i)
      return -1;
    k = k * 4 + t.f[i] - (t.f[i] > i);
  }
  int g = 0;
  if constexpr (TYPE == 2)
    g = mid[t.a[0]][t.a[1]][t.a[2]];
  else {
    int u[3] = {};
    for (int i = 0; i < p0; i++) {
      int v = pid[t.a[2 * i]][t.a[2 * i + 1]];
      if (!v)
        return -1;
      if (v < 0)
        s = -s;
      u[i] = abs(v) - 1;
    }
    sort(u, u + p0);
    g = aid[u[0]][u[1]][u[2]];
  }
  return k * aux.size() + g;
}
int charge(const Frame &t) {
  int a = n;
  for (int i = 0; i < 4; i++)
    if (t.f[i] == 4)
      a += (i < nv ? 1 : -1);
  if constexpr (TYPE == 2)
    a += (t.a[1] == 4) + (t.a[2] == 4) - (t.a[0] == 4);
  else
    for (int i = 0; i < 2 * p0; i++)
      a += (upper_pair ? 1 : -1) * (t.a[i] == 4);
  return a;
}
Frame permute(const Frame &t, const Perm &p) {
  Frame u{};
  for (int i = 0; i < 4; i++)
    u.f[p[i]] = p[t.f[i]];
  for (int i = 0; i < (TYPE == 2 ? 3 : 2 * p0); i++)
    u.a[i] = p[t.a[i]];
  return u;
}
vector<Frame> frames[max_ch + 1], sub[max_ch + 1];
void bases() {
  vector<int> have(256 * aux.size());
  for (int h = 0; h < 256; h++)
    for (auto a : aux) {
      Frame t{};
      t.a = a;
      int b = h;
      for (int i = 0; i < 4; i++) {
        t.f[i] = b % 4;
        t.f[i] += t.f[i] >= i;
        b /= 4;
      }
      int q = charge(t);
      assert(q >= K + 1);
      if (q > max_ch)
        continue;
      frames[q].push_back(t);
      int s = 1;
      if (have[basekey(t, s)])
        continue;
      sub[q].push_back(t);
      for (auto &[p, k] : permutations)
        have[basekey(permute(t, p), s)] = 1;
    }
}
#endif
constexpr int Bad = -100000000;
int binom[71][6];
void choose() {
  for (int i = 0; i < 71; i++) {
    binom[i][0] = 1;
    for (int j = 1; j <= 5; j++)
      binom[i][j] = i ? binom[i - 1][j - 1] + binom[i - 1][j] : 0;
  }
}
struct Tuple {
  array<int, K> q{};
  int c = 0;
};
// Modes 0,1,2 are the target, the Lie primitive and the bracket primitive.
struct Table {
  int mode, nq, vars = 0;
  vector<int> ids, offs, ix;
  vector<Tuple> labels[max_ch + 1];
  vector<Data> reps;
  Table(int m)
      : mode(m), nq(K - m), offs(256 * aux.size(), -1),
        ix(binom[70][nq] * (mode == 2 ? 160 : 1), -1) {
    tuples({}, 0, 0, 0);
    for (int i = min_charge; i <= 2 * K; ++i)
      for (auto &f : frames[i]) {
        int s = 1, b = basekey(f, s);
        offs[b] = ids.size();
        ids.resize(ids.size() + labels[i].size());
      }
    for (int i = min_charge; i <= 2 * K; i++)
      for (auto &f : sub[i])
        for (auto q : labels[i])
          orbit(make(f, q));
  }
  int code(const Tuple &t) const {
    int v = 0;
    for (int i = 0; i < nq; i++)
      v += binom[t.q[i]][i + 1];
    return v + binom[70][nq] * t.c;
  }
  void tuples(Tuple t, int j, int start, int w) {
    if (j == nq) {
      for (int z = 0; z < (mode == 2 ? 160 : 1); z++) {
        t.c = z;
        int g = w + (mode == 2 ? cw[z] : 0);
        if (g < min_charge)
          continue;
        assert(g <= 2 * K);
        int b = code(t);
        assert(b >= 0 && b < int(ix.size()) && ix[b] < 0);
        ix[b] = labels[g].size();
        labels[g].push_back(t);
      }
      return;
    }
    for (int i = start; i < 70; i++) {
      t.q[j] = i;
      tuples(t, j + 1, i + 1, w + qw[i]);
    }
  }
  Data make(const Frame &f, const Tuple &u) const {
    Data t{};
    static_cast<Frame &>(t) = f;
    for (int i = 0; i < nq; i++)
      t.q[i] = qb[u.q[i]];
    if (mode == 2)
      t.c = cb[u.c];
    return t;
  }
  int key(const Data &t, int &s) const {
    int g = basekey(t, s);
    if (g < 0)
      return -1;
    Tuple r{};
    for (int i = 0; i < nq; i++) {
      auto x = t.q[i];
      int k = qid[x[0]][x[1]][x[2]], j = i;
      if (k < 0)
        return -1;
      while (j > 0 && r.q[j - 1] > k) {
        r.q[j] = r.q[j - 1];
        j--;
        s = -s;
      }
      if (j > 0 && r.q[j - 1] == k)
        return -1;
      r.q[j] = k;
    }
    if (mode == 2) {
      auto x = t.c;
      r.c = cid[x[0]][x[1]][x[2]][x[3]];
      if (r.c < 0)
        return -1;
    }
    int q = mode == 2 ? cw[r.c] : 0;
    for (int a = 0; a < nq; ++a)
      q += qw[r.q[a]];
    assert(q == charge(t));
    int z = ix[code(r)];
    if (z < 0)
      return -1;
    assert(offs[g] >= 0);
    return offs[g] + z;
  }
  void orbit(const Data &t) {
    int s = 1, id = key(t, s);
    if (id < 0 || ids[id])
      return;
    assert(s == 1);
    vector<int> js;
    bool bad = false;
    for (auto &[p, sg] : permutations) {
      auto u = t;
      static_cast<Frame &>(u) = permute(t, p);
      for (int i = 0; i < nq; i++)
        for (auto &h : u.q[i])
          h = p[h];
      if (mode == 2)
        for (auto &h : u.c)
          h = p[h];
      int sign = sg;
      int k = key(u, sign);
      assert(k >= 0);
      if (ids[k] && ids[k] != sign * (vars + 1))
        bad = true;
      ids[k] = sign * (vars + 1);
      js.push_back(k);
    }
    if (bad)
      for (auto k : js)
        ids[k] = Bad;
    else {
      vars++;
      reps.push_back(t);
    }
  }
  void put(Row &r, const Data &t, int z, int offs = 0) const {
    int s = 1, k = key(t, s);
    if (k < 0)
      return;
    assert(k < int(ids.size()));
    int y = ids[k];
    assert(y != 0);
    if (y != Bad)
      r.emplace_back(abs(y) - 1 + offs, y < 0 ? -s * z : s * z);
  }
};
template <class F>
void action(const Data &t, int nq, bool cubic, int i, int j, int w, F emit) {
#if K == 4 || defined(SINGLE_ACTIVE_DOUBLE)
  int r = t.a[0];
  assert(i >= 3);
  if (i == j)
    emit(t, (d + (i == 3 ? sym - r : r)) * w);
  else if (j >= 3) {
    int b = j == 4 ? r : sym - r;
    if (b) {
      auto u = t;
      u.a[0] += (j == 4 ? -1 : 1);
      emit(u, b * w);
    }
  }
  if (t.f[3] == j) {
    auto u = t;
    u.f[3] = i;
    emit(u, w);
  }
#else
  if (i == j)
    emit(t, n * w);
  for (int r = 0; r < 4; r++) {
    auto u = t;
    if (r < nv && t.f[r] == j) {
      u.f[r] = i;
      emit(u, w);
    }
    if (r >= nv && t.f[r] == i) {
      u.f[r] = j;
      emit(u, -w);
    }
  }
  for (int a = 0; a < (TYPE == 2 ? 3 : 2 * p0); a++) {
    auto u = t;
    if ((TYPE == 2 && a) || upper_pair) {
      if (t.a[a] == j) {
        u.a[a] = i;
        emit(u, w);
      }
    } else if (t.a[a] == i) {
      u.a[a] = j;
      emit(u, -w);
    }
  }
#endif
  for (int a = 0; a < nq; a++) {
    if (t.q[a][0] == j) {
      auto u = t;
      u.q[a][0] = i;
      emit(u, w);
    }
    for (int b = 1; b < 3; b++)
      if (t.q[a][b] == i) {
        auto u = t;
        u.q[a][b] = j;
        emit(u, -w);
      }
  }
  if (cubic) {
    if (t.c[0] == j) {
      auto u = t;
      u.c[0] = i;
      emit(u, w);
    }
    for (int b = 1; b < 4; b++)
      if (t.c[b] == i) {
        auto u = t;
        u.c[b] = j;
        emit(u, -w);
      }
  }
}
// The single-row calculation retains the GL2 action on labels four and five.
template <class F> void low(const Data &t, int nq, Q q, int w, F emit) {
  int a = q[0], b = q[1], c = q[2];
  if (a < (passive ? nv : 4) && (!single_row || a == 3)) {
    action(t, nq, false, a, c, w,
           [&](auto &v, int z) { action(v, nq, false, a, b, z, emit); });
    if (a == b)
      action(t, nq, false, a, c, -w, emit);
  }
  for (int r = (single_row ? 3 : 0); r < nv; r++) {
    auto u = t;
    u.f[r] = a;
    if (t.f[r] == b)
      action(u, nq, false, r, c, -w, emit);
    if (t.f[r] == c)
      action(u, nq, false, r, b, -w, emit);
  }
  for (int r = nv; !passive && r < 4; r++)
    if (t.f[r] == a) {
      auto u = t;
      u.f[r] = b;
      action(u, nq, false, r, c, w, emit);
      u.f[r] = c;
      action(u, nq, false, r, b, w, emit);
    }
}
// Clear denominators by 2 and 6 on the quadratic and cubic inputs.
template <class F> void expand(Data t, int nq, bool cub, int a, int w, F emit) {
  if (a < nq) {
    auto [i, j, k] = t.q[a];
    expand(t, nq, cub, a + 1, 2 * w, emit);
    if (i == j) {
      t.q[a] = {k, k, k};
      expand(t, nq, cub, a + 1, -w, emit);
    }
    if (i == k) {
      t.q[a] = {j, j, j};
      expand(t, nq, cub, a + 1, -w, emit);
    }
  } else if (cub) {
    emit(t, 6 * w);
    for (int r = 1; r <= 3; r++)
      if (t.c[r] == t.c[0]) {
        int i = t.c[r == 1 ? 2 : 1], j = t.c[r == 3 ? 2 : 3];
        assert(i <= j);
        auto u = t;
        u.c = {i, i, i, j};
        emit(u, -(i == j ? 2 : 3) * w);
      }
  } else
    emit(t, w);
}
void build(const Table &A, Data t, int w, Row &r, int offset = 0) {
  int m = A.nq;
  expand(t, m + 1, false, 0, w, [&](const auto &h, int z) {
    for (int a = 0; a <= m; a++) {
      auto u = h;
      for (int i = a; i < m; i++)
        u.q[i] = h.q[i + 1];
      low(u, m, h.q[a], a % 2 ? -z : z,
          [&](const auto &g, int v) { A.put(r, g, v, offset); });
    }
  });
}
void bracket(const Table &G, Data t, Row &r) {
  expand(t, K, false, 0, 1, [&](const auto &h, int z) {
    for (int i = 0; i < K; i++)
      for (int j = i + 1; j < K; j++) {
        auto u = h;
        int l = 0;
        for (int k = 0; k < K; k++)
          if (k != i && k != j)
            u.q[l++] = h.q[k];
        int s = (i + j) % 2 ? z : -z;
        auto act = [&](Q x, Q y, int w) {
          auto [a, b, c] = x;
          auto [d, e, f] = y;
          if (a == e) {
            u.c = {d, b, c, f};
            G.put(r, u, w);
          }
          if (a == f) {
            u.c = {d, b, c, e};
            G.put(r, u, w);
          }
        };
        act(h.q[i], h.q[j], s);
        act(h.q[j], h.q[i], -s);
      }
  });
}
template <class F> void shear(const Table &A, F emit) {
  bool cub = A.mode == 2;
  for (int g = min_charge; g < 2 * K; g++)
    for (auto &f : sub[g])
      for (auto &u : A.labels[g + 1])
        for (int j = 0; j < 4; j++) {
          Row r;
          expand(A.make(f, u), A.nq, cub, 0, 1, [&](const auto &t, int z) {
            action(t, A.nq, cub, 4, j, z,
                   [&](const auto &h, int w) { A.put(r, h, w); });
          });
          if (!r.empty())
            emit(r);
        }
}
// Alternating sums of the shear cochain dimensions in positive degrees.
int expected(const Table &A) {
  int n1 = 0, n2 = 0, n3 = 0;
  for (int g = min_charge; g < 2 * K; g++)
    for (unsigned i = 0; i < sub[g].size(); ++i) {
      n1 += 4 * A.labels[g + 1].size();
      n2 += 6 * A.labels[g + 2].size();
      if constexpr (K == 3 && single_row)
        n3 += 4 * A.labels[g + 3].size();
    }

  return n1 - n2 + n3;
}
void prep(const Table &H, const Table &F, const Table &G, Sparse &el,
          ofstream *out = nullptr) {
  int m = F.vars + G.vars;
  auto constraint = [&](const Row &r) {
    if (out) {
      for (auto [i, z] : r)
        *out << i << " " << z << " ";
      *out << "\n";
    }
  };
  Sparse inc(m, m);
  shear(G, [&](auto &r) {
    constraint(r);
    inc.add(r);
  });
  shear(F, [&](auto r) {
    for (auto &j : r)
      j.first += G.vars;
    constraint(r);
    inc.add(r);
  });
  cout << " H " << H.vars << " F " << F.vars << " G " << G.vars << " shear "
       << inc.rank;
  if (single_row)
    assert(inc.rank == expected(F) + expected(G));
  // Handle cubic exchange after subtracting F.

  int i = 0;
  for (const auto &t : H.reps) {

    Row r;
    bracket(G, t, r);
    build(F, t, 1, r, G.vars);
    int old = inc.rank;
    inc.add(r);
    if (old != inc.rank)
      el.add({{i, 1}});
    i++;
  }
  cout << " incoming " << el.rank;
  shear(H, [&](auto &r) { el.add(r); });
}
