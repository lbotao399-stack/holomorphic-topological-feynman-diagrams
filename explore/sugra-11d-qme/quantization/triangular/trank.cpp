#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;
#ifdef SECOND
constexpr int P = 257;
#else
constexpr int P = 127;
#endif
int red(long long v) {
  v %= P;
  return v < 0 ? v + P : v;
}
int inv(int v) {
  v = red(v);
  assert(v);
  int x = 1;
  for (int k = P - 2; k; k >>= 1, v = v * v % P)
    if (k & 1)
      x = x * v % P;
  return x;
}
using Row = vector<int>;
struct Span {
  vector<Row> piv;
  int rank = 0;
  Span(int n) : piv(n) {}
  bool add(Row x) {
    for (int i = 0; i < (int)piv.size(); i++) {
      int m = x[i] = red(x[i]);
      if (!m)
        continue;
      if (piv[i].empty()) {
        m = inv(m);
        for (int j = i; j < (int)x.size(); j++)
          x[j] = red((long long)m * x[j]);
        piv[i] = std::move(x);
        ++rank;
        return true;
      }
      for (int j = i + 1; j < (int)x.size(); j++)
        x[j] -= m * piv[i][j];
    }
    return false;
  }
};
mt19937 rng(P == 127 ? 12345 : 54321);
struct V {
  int x, y, z;
  V operator+(V r) const { return {red(x + r.x), red(y + r.y), red(z + r.z)}; }
  V operator*(int r) const { return {red(x * r), red(y * r), red(z * r)}; }
  int dot(V r) const { return red(x * r.x + y * r.y + z * r.z); }
  V cross(V r) const {
    return {red(y * r.z - z * r.y), red(z * r.x - x * r.z),
            red(x * r.y - y * r.x)};
  }
};
V randomV() { return {(int)(rng() % P), (int)(rng() % P), (int)(rng() % P)}; }
struct Wave {
  V p, u;
};
struct Test {
  Wave v[9];
};
Test sample(int n) {
  Test t = {};
  for (int i = 0; i <= n; i++) {
    t.v[i].p = randomV();
    t.v[i].u = t.v[i].p.cross(randomV());
  }
  return t;
}
using Word = array<uint16_t, 12>;
#ifdef SECOND
constexpr int L = 8;
using Vec = uint32_t __attribute__((vector_size(L * 4)));
#else
constexpr int L = 16;
using Vec = uint16_t __attribute__((vector_size(L * 2)));
#endif
using Data = vector<Vec>;
#ifdef SECOND
inline Vec fold(Vec z) { return z % 257u; }
#else
inline Vec fold(Vec z) { return (z & 127) + (z >> 7); }
#endif
int rowidx(int i, int j) { return i * 8 + j; }
int tripidx(int i, int j, int k) { return 64 + i * 64 + j * 8 + k; }
struct Evaluator {
  int n, nt, nw;
  vector<Data> f;
  Evaluator(int n, const vector<Test> &tests)
      : n(n), nt(tests.size()), nw((nt + L - 1) / L), f(64 + 8 * 64, Data(nw)) {
    for (int l = 0; l < nt; l++) {
      auto x = tests[l].v;
      for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) {
          if (i != j && i < n)
            f[rowidx(i, j)][l / L][l % L] = x[j].p.dot(x[i].u);
          for (int k = j + 1; k <= n; k++)
            if (i < j) {
              int y = x[i].p.cross(x[j].p).dot(x[k].p);
              f[tripidx(i, j, k)][l / L][l % L] = y;
              f[tripidx(j, k, i)][l / L][l % L] = y;
              f[tripidx(k, i, j)][l / L][l % L] = y;
              f[tripidx(i, k, j)][l / L][l % L] = red(-y);
              f[tripidx(j, i, k)][l / L][l % L] = red(-y);
              f[tripidx(k, j, i)][l / L][l % L] = red(-y);
            }
        }
    }
  }
  template <int N> Row calc(const vector<Word> &cols) const {
    assert(n == N);
    Data acc(nw);
    for (unsigned l = 0; l < cols.size(); l++) {
      auto &w = cols[l];
      bool odd = w[11];
      const Vec *list[11];
      for (int j = 0; j < N + 4; j++)
        list[j] = f[w[j]].data();
      for (int k = 0; k < nw; k++) {
        Vec v = list[0][k];
        for (int j = 1; j < N + 4; j++) {
          v = fold(v * list[j][k]);
          if (j % 3 == 0)
            v = fold(v);
        }
        if (odd)
          acc[k] += (uint16_t)(P * 4) - v;
        else
          acc[k] += v;
      }
      if ((l & 63) == 63)
        for (auto &x : acc)
          x = fold(x);
    }
    Row ret(nt);
    for (int i = 0; i < nt; i++)
      ret[i] = acc[i / L][i % L] % P;
    return ret;
  }
  Row eval(const vector<Word> &cols) const {
    return n == 6 ? calc<6>(cols) : calc<7>(cols);
  }
};
vector<Row> perms(const string &p) {
  int n = p.size();
  vector<Row> ans;
  Row a(n + 1);
  iota(a.begin(), a.end(), 0);
  auto go = [&](auto &go, int i) -> void {
    if (i == n) {
      int sign = 0;
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
          sign ^= (a[i] > a[j]);
      ans.push_back(a);
      ans.back().push_back(sign);
      return;
    }
    for (int j = i; j < n && p[i] == p[j]; j++) {
      swap(a[i], a[j]);
      go(go, i + 1);
      swap(a[i], a[j]);
    }
  };
  go(go, 0);
  return ans;
}
vector<Word> signs(const Row &r, const vector<Row> &perm, int n) {
  vector<Word> out(perm.size());
  int i = 0;
  for (auto &p : perm) {
    auto &w = out[i++];
    for (int j = 0; j < n; j++)
      w[j] = rowidx(p[j], p[r[j]]);
    for (int j = 0; j < 4; j++)
      w[n + j] =
          tripidx(p[r[n + 3 * j]], p[r[n + 3 * j + 1]], p[r[n + 3 * j + 2]]);
    w[11] = p[n + 1];
  }
  return out;
}
struct Profile {
  string h;
  int s, n, dim, offset;
  vector<Test> tests;
  vector<vector<Word>> basis;
  Profile(string h, int s, int dim, int offset)
      : h(h), s(s), n(h.size()), dim(dim), offset(offset) {
    for (int i = 0; i < dim + 4; i++)
      tests.push_back(sample(n));
  }
  void generate() {
    Row r;
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= h[i] - '0'; j++)
        r.push_back(i);
    for (int i = 0; i < s; i++)
      r.push_back(n);
    assert(r.size() == n + 12);
    auto perm = perms(h);
    Evaluator ev(n, tests);
    Span span(tests.size());
    set<Row> seen;
    int tried = 0;
    while (basis.size() < dim && tried < dim * 15 + 1000) {
      shuffle(r.begin(), r.end(), rng);
      bool ok = true;
      for (int j = 0; j < n; j++)
        if (r[j] == j)
          ok = false;
      for (int j = n; j < n + 12; j += 3)
        if (r[j] == r[j + 1] || r[j] == r[j + 2] || r[j + 1] == r[j + 2])
          ok = false;
      if (!ok || !seen.insert(r).second)
        continue;
      ++tried;
      auto c = signs(r, perm, n);
      if (span.add(ev.eval(c)))
        basis.push_back(std::move(c));
    }
    cerr << "basis " << s << " " << h << " " << dim << " " << basis.size()
         << " tries " << tried << "\n";
    assert((int)basis.size() == dim);
  }
};
// C[t^k] on the monomial basis, from the values at 0 through maxd.
vector<int> interpolation(int maxd, int t) {
  vector<int> c;
  for (int i = 0; i <= maxd; i++) {
    Row v(1, 1);
    for (int j = 0; j <= maxd; j++)
      if (i != j) {
        int q = inv(i - j);
        v.push_back(0);
        for (int k = v.size() - 1; k >= 0; k--)
          v[k] = red(((k ? v[k - 1] : 0) - j * v[k]) * q);
      }
    c.push_back(v[t]);
  }
  for (int d = 0; d <= maxd; d++) {
    int v = 0;
    for (int i = 0; i <= maxd; i++) {
      int w = c[i];
      for (int j = 0; j < d; j++)
        w = w * i % P;
      v += w;
    }
    assert(v % P == int(d == t));
  }
  return c;
}
// Return the evaluated differential, with one row per rational contraction.
using Matrix = vector<Row>;
int deriv(vector<Profile> &src, vector<Profile> &tgt, int tsize,
          Matrix &evaluated) {
  Span span(tsize);
  for (auto &A : src) {
    vector<Row> mat(A.dim, Row(tsize));
    for (auto &B : tgt) {
      if (B.s > A.s)
        continue;
      for (int i = 0; i < B.n; i++)
        for (int j = i + 1; j <= B.n; j++) {
          int u = B.h[i] - '0', v = j == B.n ? B.s : B.h[j] - '0';
          int mark = j == B.n;
          if (A.s != B.s + mark * u)
            continue;
          string W;
          for (int k = 0; k < B.n; k++)
            if (i != k && j != k)
              W += B.h[k];
          int pos = 0;
          if (mark)
            pos = W.size();
          else {
            pos =
                lower_bound(W.begin(), W.end(), char('0' + u + v)) - W.begin();
            W.insert(W.begin() + pos, char('0' + u + v));
          }
          if (W != A.h)
            continue;
          int sgn = (i + j + pos) % 2 ? -1 : 1;
          auto coeff =
              interpolation(u + v + (mark ? 0 : 2), v + (mark ? -1 : 1));
          for (int t = 0; t < (int)coeff.size(); t++) {
            if (!coeff[t])
              continue;
            vector<Test> ts;
            ts.reserve(B.tests.size());
            for (auto &test : B.tests) {
              Test a = {};
              Wave X = test.v[i], Y = test.v[j];
              int k = 0;
              for (int l = 0; l <= B.n; l++)
                if (i != l && j != l) {
                  if (k == pos)
                    ++k;
                  a.v[k++] = test.v[l];
                }
              a.v[pos].p = X.p + Y.p * t;
              a.v[pos].u = Y.u * (t * Y.p.dot(X.u)) + X.u * (-X.p.dot(Y.u));
              assert(!a.v[pos].u.dot(a.v[pos].p));
              ts.push_back(a);
            }
            Evaluator ev(A.n, ts);
            for (int a = 0; a < A.dim; a++) {
              Row y = ev.eval(A.basis[a]);
              for (int k = 0; k < (int)y.size(); k++) {
                int mul = mark ? B.tests[k].v[j].p.dot(B.tests[k].v[i].u) : 1;
                mat[a][B.offset + k] += red(sgn * coeff[t] * mul * y[k]);
              }
            }
          }
        }
    }
    for (auto &r : mat) {
      for (auto &x : r)
        x = red(x);
      span.add(r);
      evaluated.push_back(std::move(r));
    }
    cerr << "differential " << A.s << " " << A.h << " rank " << span.rank
         << "\n";
  }
  return span.rank;
}
// Eliminate the middle evaluation map on each Taylor profile.
// Apply all outgoing tests to every incoming cochain.
void square_zero(const vector<Profile> &mid, const Matrix &first,
                 const Matrix &second) {
  int last = second.at(0).size(), base = 0;
  Matrix check(first.size(), Row(last));
  for (auto &m : mid) {
    int N = m.tests.size();
    Evaluator ev(7, m.tests);
    Span span(N);
    for (int j = 0; j < m.dim; ++j) {
      Row r = ev.eval(m.basis[j]);
      r.insert(r.end(), second[base + j].begin(), second[base + j].end());
      assert(span.add(std::move(r)));
    }
    base += m.dim;
    for (size_t i = 0; i < first.size(); ++i) {
      auto start = first[i].begin() + m.offset;
      Row r(start, start + N);
      for (int j = 0; j < N; j++) {
        int v = red(r[j]);
        if (!v)
          continue;
        auto &p = span.piv[j];
        assert(!p.empty());
        for (int k = j + 1; k < N; k++)
          r[k] -= v * p[k];
        for (int k = 0; k < last; k++)
          check[i][k] += v * p[N + k];
      }
    }
  }
  assert(base == (int)second.size());
  for (auto &r : check)
    for (auto x : r)
      assert(red(x) == 0);
  cout << "successive products zero " << first.size() << " x " << last << "\n";
}
#ifndef TESTING
int main(int argc, char **argv) {
  assert(argc == 3);
  int lo = atoi(argv[1]), hi = atoi(argv[2]);
  int s, d;
  string p;
  map<int, vector<Profile>> levels;
  map<int, int> m, n;
  while (cin >> s >> p >> d)
    if (s >= lo && s <= hi) {
      int q = p.size();
      levels[q].emplace_back(p, s, d, m[q]);
      m[q] += d + 4;
      n[q] += d;
    }
  for (int q : {6, 7})
    for (auto &pr : levels[q])
      pr.generate();
  Matrix first, second;
  auto a = deriv(levels[6], levels[7], m[7], first),
       b = deriv(levels[7], levels[8], m[8], second);
  square_zero(levels[7], first, second);
  if (lo == 1 && hi == 6) {
    assert(n[6] == 2437 && n[7] == 2109 && n[8] == 994);
    assert(a == 1333 && b == 776);
  }
  cout << "prime " << P << " grades " << lo << " " << hi << " dimensions "
       << n[6] << " -> " << n[7] << " -> " << n[8] << " ranks " << a << " " << b
       << " gap " << n[7] - a - b << "\n";
}

#endif
