// Alternating functions with a scalar or a tangent output.
#define TESTING
#include "../trank.cpp"
namespace opposite {
constexpr int SIG = -1;
struct Test {
  Wave v[11];
};
Test sample(int n) {
  Test t = {};
  for (int i = 0; i <= n + 2; i++) {
    t.v[i].p = randomV();
    t.v[i].u = t.v[i].p.cross(randomV());
  }
  return t;
}
int rowidx(int i, int j) { return i * 9 + j; }
int tripidx(int i, int j, int k) { return 81 + i * 81 + j * 9 + k; }
struct Evaluator {
  int n, nt, nw;
  vector<Data> f;
  Evaluator(int n, const vector<Test> &tests, bool extra)
      : n(n), nt(tests.size()), nw((nt + L - 1) / L), f(81 + 9 * 81, Data(nw)) {
    assert(n + int(extra) <= 7);
    for (int l = 0; l < nt; l++) {
      auto x = tests[l].v;
      for (int i = 0; i <= n + int(extra) + 1; i++)
        for (int j = 0; j <= n + int(extra) + 1; j++) {
          if (i != j && i < n)
            f[rowidx(i, j)][l / L][l % L] = x[j].p.dot(x[i].u);
          for (int k = j + 1; k <= n + int(extra) + 1; k++)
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
    return n == 2   ? calc<2>(cols)
           : n == 3 ? calc<3>(cols)
           : n == 4 ? calc<4>(cols)
           : n == 5 ? calc<5>(cols)
           : n == 6 ? calc<6>(cols)
                    : calc<7>(cols);
  }
};
vector<Row> perms(const string &p, bool equal) {
  int n = p.size();
  vector<Row> ans;
  Row a(n + 3);
  iota(a.begin(), a.end(), 0);
  auto go = [&](auto &go, int i) -> void {
    if (i == n) {
      int sign = 0;
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
          sign ^= (a[i] > a[j]);
      ans.push_back(a);
      ans.back().push_back(sign);
      if (equal) {
        ans.push_back(a);
        swap(ans.back()[n], ans.back()[n + 1]);
        ans.back().push_back(sign ^ (SIG == -1));
      }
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
    w[11] = p[n + 3];
  }
  return out;
}
struct Profile {
  string h;
  bool extra;
  int s, r2, n, dim, offset;
  vector<Test> tests;
  vector<vector<Word>> basis;
  Profile(string h, int s, int r2, int dim, int offset, bool extra = false)
      : h(h), extra(extra), s(s), r2(r2), n(h.size()), dim(dim),
        offset(offset) {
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
    for (int j = 0; j < r2; j++)
      r.push_back(n + 1);
    if (extra)
      r.push_back(n + 2);
    assert(r.size() == n + 12);
    auto perm = perms(h, s == r2);
    Evaluator ev(n, tests, extra);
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
        for (int j = i + 1; j <= B.n + 1; j++) {
          int u = B.h[i] - '0', v = j == B.n  ? B.s
                                    : j > B.n ? B.r2
                                              : B.h[j] - '0';
          int mark = j >= B.n;
          int x = B.s + (j == B.n ? u : 0), y = B.r2 + (j > B.n ? u : 0);
          bool rev = x > y;
          if (rev)
            swap(x, y);
          if (A.s != x || A.r2 != y)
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
          int sgn = (mark ? i + 1 : i + j + pos) % 2 ? -1 : 1;
          if (mark) {
            pos += int(j > B.n) ^ rev;
            if (rev)
              sgn *= SIG;
          }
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
              for (int l = 0; l <= B.n + 1; l++)
                if (i != l && j != l) {
                  if (k == pos)
                    ++k;
                  a.v[k++] = test.v[l];
                }
              if (A.extra)
                a.v[A.n + 2] = test.v[B.n + 2];
              a.v[pos].p = X.p + Y.p * t;
              a.v[pos].u = Y.u * (t * Y.p.dot(X.u)) + X.u * (-X.p.dot(Y.u));
              assert(!a.v[pos].u.dot(a.v[pos].p));
              ts.push_back(a);
            }
            Evaluator ev(A.n, ts, A.extra);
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
Matrix compose(const vector<Profile> &mid, const Matrix &first,
               const Matrix &second) {
  int last = second.at(0).size(), base = 0;
  Matrix check(first.size(), Row(last));
  for (auto &m : mid) {
    int N = m.tests.size();
    Evaluator ev(m.n, m.tests, m.extra);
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
    for (auto &x : r)
      x = red(x);
  return check;
}

Matrix divmatrix(vector<Profile> &C, vector<Profile> &S, int ns) {
  Matrix out;
  for (auto &a : C) {
    vector<Row> buf(a.dim, Row(ns));
    for (auto &b : S) {
      for (int i = 0; i < b.n + 2; i++) {
        int h = b.s - (i == b.n), t = b.r2 - (i == b.n + 1);
        bool rev = h > t;
        if (rev)
          swap(h, t);
        if (a.s != h || a.r2 != t)
          continue;
        string w = b.h;
        int pos = i;
        if (i < b.n) {
          --w[i];
          while (pos > 0 && w[pos - 1] > w[pos]) {
            swap(w[pos], w[pos - 1]);
            pos--;
          }
        }
        if (a.h != w)
          continue;
        vector<Test> ts = b.tests;
        for (auto &z : ts) {
          if (rev)
            swap(z.v[b.n], z.v[b.n + 1]);
          else
            for (int k = i; k > pos; k--)
              swap(z.v[k - 1], z.v[k]);
          int k = rev ? b.n : pos;
          z.v[b.n + 2].p = z.v[k].p;
        }
        Evaluator ev(a.n, ts, a.extra);
        int sig = rev ? -1 : ((i - pos) % 2 ? -1 : 1);
        for (int j = 0; j < a.dim; j++) {
          auto y = ev.eval(a.basis[j]);
          for (int k = 0; k < (int)y.size(); k++)
            buf[j][b.offset + k] += sig * y[k];
        }
      }
    }
    for (auto &r : buf) {
      for (auto &v : r)
        v = red(v);
      out.push_back(std::move(r));
    }
  }
  return out;
}

int run() {
  map<int, vector<Profile>> pieces[2];
  map<int, int> m[2], n[2];
  map<int, Matrix> differentials[2];
  int s, t, b, d;
  string h;
  while (cin >> b >> s >> t >> h >> d) {
    int q = h.size();
    pieces[b][q].emplace_back(h, s, t, d, m[b][q], b);
    m[b][q] += d + 4;
    n[b][q] += d;
  }
  long long verified = 0;
  for (int b = 0; b <= 1; b++) {
    int first = 2 + b, last = 8 - b;
    cout << "prime " << P << " output degree " << b << " dimensions";
    for (int q = first; q <= last; q++)
      cout << " " << n[b][q];
    cout << " ranks";
    for (int q = first; q < last; q++) {
      auto &source = pieces[b][q], &target = pieces[b][q + 1];
      for (auto &a : source)
        a.generate();
      int r = deriv(source, target, m[b][q + 1], differentials[b][q]);
      cout << " " << r;
      vector<int> expected = b ? vector<int>{556, 1319, 1287, 561}
                               : vector<int>{34, 318, 1028, 1414, 901, 273};
      assert(expected[q - first] == r);
      if (q > first) {
        auto matrix =
            compose(source, differentials[b][q - 1], differentials[b][q]);
        for (auto &row : matrix)
          for (int z : row) {
            assert(!z);
            verified++;
          }
      }
    }
    cout << "\n";
  }
  cout << "successive products zero " << verified << " entries\n";
  map<int, Matrix> dv;
  for (int q : {3, 4, 5, 6}) {
    dv[q] = divmatrix(pieces[1][q], pieces[0][q], m[0][q]);
    if (q > 3) {
      auto left = compose(pieces[1][q], differentials[1][q - 1], dv[q]);
      auto right =
          compose(pieces[0][q - 1], dv[q - 1], differentials[0][q - 1]);
      assert(left == right);
      cout << "commuting divergence into " << q << " on " << left.size()
           << " x " << left[0].size() << " entries\n";
    }
    if (q <= 4) {
      Span z(m[0][q]);
      for (auto &v : dv[q])
        z.add(v);
      int base = z.rank;
      assert(base == (q == 3 ? 326 : 1139));
      for (auto &v : differentials[0][q - 1])
        z.add(v);
      assert(z.rank == (q == 3 ? 327 : 1164));
      cout << "arity " << q << " divergence " << base
           << " with scalar boundaries " << z.rank << "\n";
    }
  }
  int total = m[0][5] + m[1][6];
  Span z(total);
  for (auto &v : differentials[0][4]) {
    Row w = v;
    w.resize(total);
    z.add(std::move(w));
  }
  assert(z.rank == 1028);
  for (int i = 0; i < n[1][5]; i++) {
    auto &v = differentials[1][5][i];
    Row w = dv[5][i];
    w.insert(w.end(), v.begin(), v.end());
    z.add(std::move(w));
  }
  assert(z.rank == 2317);
  cout << "degree five joint rank " << z.rank << "\n";
  return 0;
}
} // namespace opposite
int main() { return opposite::run(); }
