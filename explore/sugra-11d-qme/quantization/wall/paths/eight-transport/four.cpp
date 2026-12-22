// Four-momentum arrays and the first restriction of an eight-cochain.
#include "residual.hpp"
using Q = array<int, 3>;
using Cub = array<int, 4>;
using Quint = array<Q, 5>;
struct Frame {
  array<int, 4> f, d;
};
struct Data : Frame {
  array<Q, 4> q;
  Cub y;
};
vector<Q> qb;
vector<Cub> cb;
int qid[5][5][5], cid[5][5][5][5], pid[5][5], sid[10][10];
vector<array<int, 4>> pairs;
struct Quad {
  array<int, 4> q;
  int c;
};
int qw[70], cw[175];
int modeQ(int md) { return 4 - md; }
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
          qw[qb.size()] = w;
          qid[i][j][k] = qid[i][k][j] = qb.size();
          qb.push_back({i, j, k});
        }
  for (int w = 3; w >= -1; w--)
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        for (int k = j; k < 5; k++)
          for (int l = k; l < 5; l++) {
            if ((j == 4) + (k == 4) + (l == 4) - (i == 4) != w)
              continue;
            bool bad = i == j && i == k;
            array<int, 3> p = {j, k, l};
            do {
              cid[i][p[0]][p[1]][p[2]] = bad ? -1 : int(cb.size());
            } while (next_permutation(p.begin(), p.end()));
            if (!bad) {
              cw[cb.size()] = w;
              cb.push_back({i, j, k, l});
            }
          }
  assert(cb.size() == 160 && qb.size() == 70);
  vector<pair<int, int>> l;
  for (int i = 0; i < 5; i++)
    for (int j = i + 1; j < 5; j++) {
      l.emplace_back(i, j);
      pid[i][j] = l.size();
      pid[j][i] = -int(l.size());
    }
  for (int i = 0; i < 10; i++)
    for (int j = i; j < 10; j++) {
      sid[i][j] = sid[j][i] = pairs.size();
      pairs.push_back({l[i].first, l[i].second, l[j].first, l[j].second});
    }
}
int basekey(const Frame &t, int &s) {
  int id = 0;
  for (int i = 0; i < 4; i++) {
    if (t.f[i] == i)
      return -1;
    id = id * 4 + t.f[i] - (t.f[i] > i);
  }
  int a = pid[t.d[0]][t.d[1]], b = pid[t.d[2]][t.d[3]];
  if (!a || !b)
    return -1;
  if (a * b < 0)
    s = -s;
  return id * 55 + sid[abs(a) - 1][abs(b) - 1];
}
int fw(const Frame &t) {
  int w = 8;
  for (int v : t.f)
    w += v == 4;
  for (int v : t.d)
    w -= v == 4;
  return w;
}
Frame perm(const Frame &t, const array<int, 5> &p) {
  Frame u = t;
  for (int j = 0; j < 4; j++) {
    u.f[p[j]] = p[t.f[j]];
    u.d[j] = p[t.d[j]];
  }
  return u;
}
vector<Frame> frames[10], sub[10];
void bases() {
  vector<int> have(256 * 55);
  for (int n = 0; n < 256; n++)
    for (auto d : pairs) {
      Frame t;
      t.d = d;
      int h = n;
      for (int j = 0; j < 4; j++) {
        t.f[j] = h % 4;
        t.f[j] += t.f[j] >= j;
        h /= 4;
      }
      int a = fw(t);
      if (a > 9)
        continue;
      frames[a].push_back(t);
      int s = 1;
      if (have[basekey(t, s)])
        continue;
      sub[a].push_back(t);
      array<int, 5> p = {0, 1, 2, 3, 4};
      do {
        have[basekey(perm(t, p), s)] = 1;
      } while (next_permutation(p.begin(), p.begin() + 4));
    }
  for (int i = 6; i <= 9; i++)
    cout << "charge " << i << " frames " << frames[i].size() << " reps "
         << sub[i].size() << endl;
}
constexpr int Nbad = -999999;
// Modes 0,1,2 are four quadratics, three quadratics, and two plus one cubic.
struct Table {
  int mode, n, vars = 0, symcount = 0;
  vector<int> ids, ix;
  vector<Quad> qp[10];
  vector<Data> reps;
  Table(int m)
      : mode(m), n(modeQ(m)), ix(m == 0   ? 916895
                                 : m == 1 ? 54740
                                          : 2415 * 160,
                                 -1) {
    for (int l = 0; l < (m ? 1 : 70); l++)
      for (int k = 0; k < (m == 0 ? l : m == 1 ? 70 : 1); k++)
        for (int j = 0; j < (m == 2 ? 70 : k); j++)
          for (int i = 0; i < j; i++)
            for (int c = 0; c < (m == 2 ? 160 : 1); c++) {
              int w = qw[i] + qw[j] + (m < 2 ? qw[k] : cw[c]) +
                      (m == 0 ? qw[l] : 0);
              if (w < 6)
                continue;
              Quad q = {{i, j, k, l}, c};
              qp[w].push_back(q);
              int z = code(q);
              assert(z >= 0 && z < int(ix.size()));
              ix[z] = symcount++;
            }
    ids.resize(256 * 55 * symcount);
    for (int i = 6; i <= 8; i++)
      for (auto &f : sub[i])
        for (auto q : qp[i])
          orbit(make(f, q));
    cout << "mode " << m << " width " << symcount << " variables " << vars
         << endl;
  }
  int code(Quad q) const {
    int i = q.q[0], j = q.q[1], k = q.q[2], l = q.q[3];
    int z = i + j * (j - 1) / 2;
    if (mode == 2)
      return z + 2415 * q.c;
    z += k * (k - 1) * (k - 2) / 6;
    if (mode == 0)
      z += l * (l - 1) * (l - 2) * (l - 3) / 24;
    return z;
  }
  Data make(const Frame &f, Quad q) const {
    Data t{};
    static_cast<Frame &>(t) = f;
    for (int i = 0; i < n; i++)
      t.q[i] = qb[q.q[i]];
    if (mode == 2)
      t.y = cb[q.c];
    return t;
  }
  int key(const Data &t, int &s) const {
    int b = basekey(t, s);
    if (b < 0)
      return -1;
    Quad q{};
    for (int k = 0; k < n; k++) {
      auto x = t.q[k];
      int j = k, h = qid[x[0]][x[1]][x[2]];
      if (h < 0)
        return -1;
      while (j > 0 && q.q[j - 1] > h) {
        q.q[j] = q.q[j - 1];
        s = -s;
        j--;
      }
      if (j > 0 && q.q[j - 1] == h)
        return -1;
      q.q[j] = h;
    }
    if (mode == 2) {
      auto x = t.y;
      q.c = cid[x[0]][x[1]][x[2]][x[3]];
      if (q.c < 0)
        return -1;
    }
    int z = ix[code(q)];
    if (z < 0)
      return -1;
    return b * symcount + z;
  }
  void orbit(Data t) {
    int s = 1, idx = key(t, s);
    if (idx < 0 || ids[idx])
      return;
    assert(s == 1);
    vector<int> js;
    bool bad = false;
    array<int, 5> p = {0, 1, 2, 3, 4};
    do {
      Data u = t;
      static_cast<Frame &>(u) = perm(t, p);
      for (auto &x : u.q)
        for (int &e : x)
          e = p[e];
      for (int &e : u.y)
        e = p[e];
      s = 1;
      for (int j = 0; j < 4; j++)
        for (int i = 0; i < j; i++)
          if (p[i] > p[j])
            s = -s;
      int b = key(u, s);
      assert(b >= 0);
      if (ids[b] && ids[b] != s * (vars + 1))
        bad = true;
      ids[b] = s * (vars + 1);
      js.push_back(b);
    } while (next_permutation(p.begin(), p.begin() + 4));
    if (bad)
      for (int b : js)
        ids[b] = Nbad;
    else {
      vars++;
      reps.push_back(t);
    }
  }
  void put(Row &r, const Data &t, int z, int offs = 0) const {
    int s = 1, b = key(t, s);
    if (b < 0)
      return;
    int v = ids[b];
    assert(v);
    if (v != Nbad)
      r.emplace_back(abs(v) - 1 + offs, v > 0 ? s * z : -s * z);
  }
};
template <class F>
void action(const Data &t, int n, int i, int j, int w, F emit) {
  if (i == j)
    emit(t, 8 * w);
  for (int k = 0; k < 4; k++) {
    if (t.f[k] == j) {
      auto h = t;
      h.f[k] = i;
      emit(h, w);
    }
    if (t.d[k] == i) {
      auto h = t;
      h.d[k] = j;
      emit(h, -w);
    }
  }
  for (int k = 0; k < n; k++) {
    if (t.q[k][0] == j) {
      auto h = t;
      h.q[k][0] = i;
      emit(h, w);
    }
    for (int l = 1; l <= 2; l++)
      if (t.q[k][l] == i) {
        auto h = t;
        h.q[k][l] = j;
        emit(h, -w);
      }
  }
  if (n == 2) {
    if (t.y[0] == j) {
      auto h = t;
      h.y[0] = i;
      emit(h, w);
    }
    for (int l = 1; l <= 3; l++)
      if (t.y[l] == i) {
        auto h = t;
        h.y[l] = j;
        emit(h, -w);
      }
  }
}
template <class F> void low(const Data &t, int n, Q q, int w, F emit) {
  int a = q[0], b = q[1], c = q[2];
  if (a < 4) {
    action(t, n, a, c, w, [&](auto &h, int z) { action(h, n, a, b, z, emit); });
    if (a == b)
      action(t, n, a, c, -w, emit);
  }
  for (int r = 0; r < 4; r++) {
    auto h = t;
    h.f[r] = a;
    if (t.f[r] == b)
      action(h, n, r, c, -w, emit);
    if (t.f[r] == c)
      action(h, n, r, b, -w, emit);
  }
}
template <size_t N, class F> void expand(array<Q, N> q, int s, int w, F emit) {
  if (s == N) {
    emit(q, w);
    return;
  }
  auto [a, b, c] = q[s];
  expand(q, s + 1, 2 * w, emit);
  if (a == b) {
    q[s] = {c, c, c};
    expand(q, s + 1, -w, emit);
  }
  if (a == c) {
    q[s] = {b, b, b};
    expand(q, s + 1, -w, emit);
  }
}
template <size_t N>
void build(const Table &t, Data f, array<Q, N> q, int w, Row &r) {
  auto emit = [&](auto &h, int z) { t.put(r, h, z); };
  expand(q, 0, w, [&](auto x, int c) {
    for (int i = 0; i < N; i++) {
      int p = 0;
      for (int j = 0; j < N; j++)
        if (i != j)
          f.q[p++] = x[j];
      low(f, N - 1, x[i], (i % 2 ? -1 : 1) * c, emit);
    }
  });
}
template <class Emit> void shears(const Table &A, Emit emit) {
  int n = A.n;
  Row r;
  for (int a = 6; a <= 7; a++)
    for (auto &f : sub[a])
      for (auto &q : A.qp[a + 1])
        for (int j = 0; j < 4; j++) {
          auto t = A.make(f, q);
          r.clear();
          auto visit = [&](const Data &x, int z) { A.put(r, x, z); };
          if (n == 2)
            action(t, n, 4, j, 1, visit);
          else
            expand(t.q, 0, 1, [&](auto v, int w) {
              auto h = t;
              h.q = v;
              action(h, n, 4, j, w, visit);
            });
          emit(r);
        }
}
void bpair(Row &r, const Table &U, const Data &f, int offset) {
  expand(f.q, 0, 1, [&](auto x, int w) {
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) {
        auto h = f;
        int k = 0;
        for (int l = 0; l < 4; l++)
          if (l != i && l != j)
            h.q[k++] = x[l];
        int z = (i + j) % 2 ? w : -w;
        auto term = [&](Q p, Q q, int s) {
          auto [a, b, c] = p;
          auto [d, e, g] = q;
          if (a == e) {
            h.y = {d, b, c, g};
            U.put(r, h, s, offset);
          }
          if (a == g) {
            h.y = {d, b, c, e};
            U.put(r, h, s, offset);
          }
        };
        term(x[i], x[j], z);
        term(x[j], x[i], -z);
      }
  });
}
void prep(const Table &I, const Table &T, const Table &U, Sparse &el) {
  Sparse inc(T.vars + U.vars, T.vars + U.vars);
  int rows = 0;
  shears(U, [&](Row &r) {
    inc.add(r);
    rows++;
  });
  assert(inc.rank == 3240);
  cout << "U shear " << inc.rank << " of " << rows << endl;
  Row r;
  int ix = 0;
  for (auto &t : I.reps) {
    r.clear();
    bpair(r, U, t, 0);
    Row w;
    build(T, t, t.q, 1, w);
    for (auto [j, z] : w)
      r.emplace_back(j + U.vars, z);
    int old = inc.rank;
    inc.add(r);
    if (inc.rank > old)
      el.add({{ix, 1}});
    ix++;
  }
  assert(el.rank == 11031);
  cout << "incoming " << el.rank << " of " << inc.n << "; total " << inc.rank
       << endl;
  shears(I, [&](Row &r) { el.add(r); });
  cout << "I shear " << el.rank << endl;
}

int main() {
  cout << "prime " << P << endl;
  init();
  bases();
  Table I(0), T(1), U(2);
  Sparse el(I.vars, 300);
  prep(I, T, U, el);
  int m, ch;
  Row r;
  struct Test {
    int w;
    vector<pair<Quint, int>> terms;
  };
  vector<Test> tests;
  while (cin >> m >> ch) {
    assert(m > 0 && m <= 23 && ch >= 6 && ch <= 9);
    vector<pair<Quint, int>> terms(m);
    for (auto &[q, k] : terms) {
      cin >> k;
      assert(abs(k) <= 72);
      k = mod(k);
      for (auto &x : q) {
        int z;
        cin >> z;
        assert(cin && z >= 0 && z < 70);
        x = qb[z];
      }
    }
    tests.push_back({ch, std::move(terms)});
  }
  Residual res;
  for (int pass = 0; pass < 2; pass++) {

    if (pass) {
      cout << "building residual " << I.vars - el.rank << endl;
      res.build(el);
      res.witness(el);
      shears(I, [&](Row &r) { res.push(el, r); });
      cout << "after shear " << res.rank << endl;
    }
    for (auto &testCase : tests) {
      auto &terms = testCase.terms;

      if (pass && res.rank == res.m)
        break;
      for (auto &f : sub[testCase.w]) {
        Data t{};
        static_cast<Frame &>(t) = f;
        r.clear();
        for (auto &[q, k] : terms)
          build(I, t, q, k, r);
        if (r.empty())
          continue;
        if (pass)
          res.push(el, r);
        else
          el.add(r);
      }
    }
    cout << "pass " << pass << " residual " << I.vars - el.rank - res.rank
         << endl;
  }
  assert(el.rank + res.rank == 38111);
}
