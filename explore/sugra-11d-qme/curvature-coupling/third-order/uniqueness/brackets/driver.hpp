#pragma once
#include "place.hpp"
string testCode(const Jets &v) {
  string s;
  for (auto &t : v)
    s += t.id();
  return s;
}
Jets testDecode(string w) {
  int j = 0;
  Jets v;
  while (j < int(w.size())) {
    Jet y{};
    y.c = w.at(j++) - '0';
    assert(y.c >= 1 && y.c <= 7);
    for (int i = 0; i < y.d(); i++) {
      y.deriv[i] = w.at(j++) - '0';
      assert(y.deriv[i] >= 0 && y.deriv[i] < 5);
      if (i)
        assert(y.deriv[i - 1] <= y.deriv[i]);
    }
    y.p = w.at(j++) - '0';
    assert(y.p >= 0 && y.p < 5);
    if (y.X()) {
      assert(find(y.deriv, y.deriv + y.d(), y.p) == y.deriv + y.d());
      y.q = -1;
    } else {
      y.q = w.at(j++) - '0';
      assert(y.q >= 0 && y.q < 5 && y.p != y.q);
    }
    v.push_back(y);
  }
  assert(testCode(v) == w);
  return v;
}
Word wordDecode(string code) {
  Word w{};
  w.b = code.at(0) - 'A';
  w.vol = code.at(1) - 'A';
  int j = 2;
  while (j < int(code.size())) {
    assert(w.n + 1 < N);
    auto &t = w.slot[w.n++];
    t.c = code.at(j++) - '0';
    assert(t.c >= 1 && t.c <= 8);
    t.d = t.c / 2 + 1;
    if (t.X())
      t.up = code.at(j++) - 'A';
    for (int i = 0; i < t.len(); i++)
      t.l[i] = code.at(j++) - 'A';
  }
  w.check();
  assert(w.code() == code);
  return w;
}
// A form with derivative multiset R and skew pair p,q is the exterior
// derivative of the monomial one-form with derivatives R+p and index q.
// For R supported in p,q there is just the original term.
template <class Read> void eachTerm(Jets &x, int h, const Read &read) {
  if (h == int(x.size())) {
    read(x);
    return;
  }
  Jet base = x[h];
  if (base.X()) {
    eachTerm(x, h + 1, read);
    return;
  }
  int counts[5] = {};
  ++counts[base.p];
  for (int i = 0; i < base.d(); ++i)
    ++counts[base.deriv[i]];
  for (int p = 0; p < 5; ++p) {
    if (p == base.q || !counts[p])
      continue;
    x[h].p = p;
    int id = 0;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < counts[i] - (i == p); ++j)
        x[h].deriv[id++] = i;
    assert(id == base.d());
    eachTerm(x, h + 1, read);
  }
  x[h] = base;
}
struct SampleSet {
  map<string, vector<pair<int, Term>>> terms;
  vector<string> ids;
  int n;
  explicit SampleSet(int n) : n(n) {}
  void insert(const Jets &x) {
    int i = int(ids.size());
    ids.push_back(testCode(x));
    int s = 0;
    for (auto &t : x)
      s += t.c;
    assert(s == 15 && int(x.size()) == n);
    Jets expanded(x);
    eachTerm(expanded, 0, [&](const Jets &letters) {
      for (int b : {1, 0}) {
        Panel a;
        if (b)
          a.D(letters);
        else
          a.Q(letters);
        for (auto &t : a.terms)
          if (t.k)
            terms[t.profile()].emplace_back(i, t);
      }
    });
  }
  // Check a bound before evaluating denominators, signs or contractions.
  void check_bound() const {
    for (const auto &block : terms) {
      int row = -1;
      uint64_t used = 0;
      for (auto &z : block.second) {
        if (z.first != row)
          used = 0, row = z.first;
        uint64_t bound = 2; // at most two bivector orientations
        int counts[9] = {};
        for (auto &t : z.second.js) {
          assert(t.c > 0 && t.c <= 8);
          bound *= ++counts[t.c];
          if (!t.X())
            bound *= 2;
          for (int j = 2; j <= t.d(); j++)
            bound *= j;
        }
        assert(z.second.k && abs(z.second.k) < 100000);
        assert(bound < (uint64_t(1) << 45));
        assert((used += bound * abs(z.second.k)) < (uint64_t(1) << 62));
      }
    }
  }
  const vector<pair<int, Term>> &entries(const Word &w) const {
    assert(w.n == n - 1 + w.b);
    return terms.at(w.profile());
  }
  void compute(const Word &w, unsigned *out) const {
    auto &T = entries(w);
    size_t k = 0;
    while (k < T.size()) {
      int idx = T[k].first;
      int64_t v = 0;
      do {
        Placed p;
        v += p.value(w, T[k].second);
        k++;
      } while (k < T.size() && T[k].first == idx);
      out[idx] = (v % P + P) % P;
    }
  }
};
struct Rank {
  // Unsigned arithmetic is exact: fewer than 30000 unreduced updates.
  int length, total = 0, det = 1;
  vector<vector<unsigned char>> rows;
  vector<int> piv;
  Rank(int l) : length(l), rows(l) { assert(l < 30000); }
  int add(unsigned *x) {
    for (int i = 0; i < length; i++) {
      int f = x[i] % P;
      if (!f)
        continue;
      if (rows[i].empty()) {
        auto &v = rows[i];
        v.resize(length - i);
        int k = 1;
        while (k * f % P != 1)
          k++;
        for (int j = i; j < length; j++)
          v[j - i] = (x[j] % P) * k % P;
        assert(v[0] == 1);
        piv.push_back(i);
        total++;
        det = det * f % P;
        return i;
      }
      auto *a = rows[i].data();
      for (int j = i + 1; j < length; j++)
        x[j] += (P - f) * a[j - i];
    }
    return -1;
  }
};
void fillbatch(const SampleSet &tests, const vector<Word> &w,
               vector<vector<unsigned>> &start, int threads) {
  atomic<int> now{0};
  vector<thread> pool;
  for (int k = 0; k < threads; k++)
    pool.emplace_back([&]() {
      for (;;) {
        size_t h = now++;
        if (h >= w.size())
          return;
        tests.compute(w[h], start[h].data());
      }
    });
  for (auto &t : pool)
    t.join();
}
