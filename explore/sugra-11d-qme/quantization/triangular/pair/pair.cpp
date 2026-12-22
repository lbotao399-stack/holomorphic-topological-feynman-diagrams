// Use the one-mark interpolation, contraction arithmetic and linear algebra.
#define TESTING
#include "../trank.cpp"

struct TwoMarks : public Evaluator {
  // A test with N ordinary fields has N+2 momentum slots.
  // The contraction count still uses N vector polarizations.
  TwoMarks(int N, const vector<Test> &ts) : Evaluator(N + 1, ts) {
    assert(N == 5 || N == 6);
    n = N;
  }
  Row eval(const vector<Word> &c) const {
    return n == 5 ? calc<5>(c) : calc<6>(c);
  }
};
vector<Row> coupled_perms(const string &p, bool equal) {
  int n = p.size();
  vector<Row> ans;
  Row a(n + 2);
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
        ans.back().push_back(sign);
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
vector<Word> mixed_words(const Row &r, const vector<Row> &perm, int n) {
  vector<Word> out(perm.size());
  int i = 0;
  for (auto &p : perm) {
    auto &w = out[i++];
    for (int j = 0; j < n; j++)
      w[j] = rowidx(p[j], p[r[j]]);
    for (int j = 0; j < 4; j++)
      w[n + j] =
          tripidx(p[r[n + 3 * j]], p[r[n + 3 * j + 1]], p[r[n + 3 * j + 2]]);
    w[11] = p[n + 2];
  }
  return out;
}
struct PairProfile {
  string h;
  int s, r2, n, dim, offset;
  vector<Test> tests;
  vector<vector<Word>> basis;
  PairProfile(string h, int s, int r2, int dim, int offset)
      : h(h), s(s), r2(r2), n(h.size()), dim(dim), offset(offset) {
    for (int i = 0; i < dim + 4; i++)
      tests.push_back(sample(n + 1));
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
    assert(r.size() == n + 12);
    auto perm = coupled_perms(h, s == r2);
    TwoMarks ev(n, tests);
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
      auto c = mixed_words(r, perm, n);
      if (span.add(ev.eval(c)))
        basis.push_back(std::move(c));
    }
    cerr << "basis " << s << " " << h << " " << dim << " " << basis.size()
         << " tries " << tried << "\n";
    assert((int)basis.size() == dim);
  }
};
// Return the evaluated differential, with one row per rational contraction.

int pair_matrix(vector<PairProfile> &src, vector<PairProfile> &tgt, int tsize,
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
              a.v[pos].p = X.p + Y.p * t;
              a.v[pos].u = Y.u * (t * Y.p.dot(X.u)) + X.u * (-X.p.dot(Y.u));
              assert(!a.v[pos].u.dot(a.v[pos].p));
              ts.push_back(a);
            }
            TwoMarks ev(A.n, ts);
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
void check_pair(const vector<PairProfile> &mid, const Matrix &first,
                const Matrix &second) {
  int last = second.at(0).size(), base = 0;
  Matrix check(first.size(), Row(last));
  for (auto &m : mid) {
    int N = m.tests.size();
    TwoMarks ev(m.n, m.tests);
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
int main() {
  int s, t, d;
  string p;
  map<int, vector<PairProfile>> levels;
  map<int, int> m, n;
  while (cin >> s >> t >> p >> d) {
    int q = p.size();
    levels[q].emplace_back(p, s, t, d, m[q]);
    m[q] += d + 4;
    n[q] += d;
  }
  for (int q : {5, 6})
    for (auto &pr : levels[q])
      pr.generate();
  Matrix first, second;
  int a = pair_matrix(levels[5], levels[6], m[6], first),
      b = pair_matrix(levels[6], levels[7], m[7], second);
  check_pair(levels[6], first, second);
  assert(n[5] == 2689 && n[6] == 2670 && n[7] == 1468 && a == 1578 &&
         b == 1092);
  cout << "prime " << P << " dimensions " << n[5] << " " << n[6] << " " << n[7]
       << " ranks " << a << " " << b << " bound " << n[6] - a - b << "\n";
}
