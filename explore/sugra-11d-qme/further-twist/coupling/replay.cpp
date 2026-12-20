// Relative all-negative Laurent row at W=15. Project to signed forms < -1.
#include "../../curvature-coupling/third-order/uniqueness/brackets/driver.hpp"
#ifdef NDEBUG
#error "Assertions must be enabled"
#endif

Word read_column(const string &code, int q) {
  Word w{};
  if (code.at(0) != 'C') {
    w = wordDecode(code);
  } else {
    // The sole two-mark source in this certificate is X_2^2 F_1^9.
    w.b = 2;
    w.vol = code.at(1) - 'A';
    assert(q == 5 && w.vol == 5);
    int lower[11] = {}, upper[11] = {};
    for (int i = 5; i < 9; ++i)
      ++upper[i]; // two bivectors, two indices each
    for (int j = 2; j < int(code.size());) {
      assert(w.n + 1 < N);
      auto &t = w.slot[w.n++];
      t.c = code.at(j++) - '0';
      assert(t.c == 1 || t.c == 2);
      t.d = t.c / 2 + 1;
      if (t.X()) {
        t.up = code.at(j++) - 'A';
        assert(9 <= t.up && t.up < 11);
        ++upper[t.up];
      }
      for (int k = 0; k < t.len(); ++k) {
        t.l[k] = code.at(j++) - 'A';
        assert(0 <= t.l[k] && t.l[k] < 11);
        ++lower[t.l[k]];
      }
    }
    for (int i = 0; i < 11; ++i) {
      assert(upper[i] == (i >= 5));
      assert(lower[i] == (i < 5 ? 5 : 1));
    }
    assert(w.profile() == "11111111122" && w.code() == code);
  }
  assert(w.n == q + 4 + w.b);
  int vectors = 0;
  for (int j = 0; j < w.n; ++j)
    vectors += w.slot[j].X();
  assert(q - 1 - 5 - vectors < -1);
  return w;
}

int64_t with_two_marks(const Word &w, const Term &term,
                       pair<int, int> external) {
  assert(w.b == 2 && w.n == int(term.js.size()));
  Placed p;
  p.n = w.n;
  p.w = &w;
  p.test = &term;
  int links = 0;
  for (int i = 0; i < w.n; ++i) {
    if (!p.prep(i))
      return 0;
    const auto &x = term.js[i];
    if (x.X()) {
      p.odd |= 1u << i;
    } else {
      for (int j = 0; j < w.n; ++j)
        if (term.js[j] == x)
          p.same[i] |= 1u << j;
      p.first[i] = p.same[i] & ((1u << i) - 1);
    }
    const auto &slot = w.slot[i];
    if (!slot.X() && slot.l[slot.d] == slot.l[slot.d + 1])
      ++links;
  }
  auto put = [&](int slot, int digit) {
    assert(0 <= digit && digit < 5);
    return (31ull ^ (1ull << digit)) << (5 * (w.vol + slot));
  };
  // Polarise on the row bivector and the one paired with the constant action.
  auto [a, b] = external;
  int c = term.a, d = term.b;
  assert(0 <= a && a < b && b < 5 && 0 <= c && c < d && d < 5);
  for (int order = 0; order < 2; ++order) {
    for (int dir = 0; dir < 4; ++dir) {
      Bits mask = put(0, dir & 1 ? b : a) | put(1, dir & 1 ? a : b) |
                  put(2, dir & 2 ? d : c) | put(3, dir & 2 ? c : d);
      p.dfs(0, mask, (1u << w.n) - 1, parity(dir) ? -1 : 1);
    }
    swap(a, c);
    swap(b, d);
  }
  return p.sum * (1 << links) * term.k;
}

struct Tests {
  int q;
  vector<pair<int, int>> marks;
  map<string, vector<pair<int, Term>>> blocks;
  explicit Tests(int q) : q(q) { assert(q == 5 || q == 6); }
  void insert(int b, const string &code) {
    assert(b == 0 || (q == 5 && b == 1));
    const Jets x = testDecode(code.substr(2 * b));
    int i = marks.size(), weight = b, vectors = 0;
    for (auto &t : x) {
      weight += t.c;
      vectors += t.X();
    }
    assert(weight == 15 && int(x.size()) == q + 5 + b);
    assert(q - 5 - vectors < -1);
    if (b) {
      int a = code.at(0) - '0', j = code.at(1) - '0';
      assert(0 <= a && a < j && j < 5);
      marks.emplace_back(a, j);
    } else
      marks.emplace_back(-1, -1);
    for (int constant : {0, 1}) {
      Panel panel;
      if (constant)
        panel.D(x);
      else
        panel.Q(x);
      for (auto &t : panel.terms) {
        if (!t.k)
          continue;
        if (b && !constant) {
          t.a = marks.back().first;
          t.b = marks.back().second;
        }
        blocks[t.profile()].emplace_back(i, std::move(t));
      }
    }
  }
  // Bound each unreduced integer entry, including both assignments of two
  // marks.
  uint64_t bound() const {
    uint64_t maximum = 0;
    for (const auto &block : blocks) {
      int b = int(block.first.size()) - (q + 4);
      assert(0 <= b && b <= 2);
      int row = -1;
      __uint128_t used = 0;
      for (const auto &[i, t] : block.second) {
        if (i != row) {
          assert(i > row);
          row = i;
          used = 0;
        }
        __uint128_t term = b == 2 ? 8 : (b ? 2 : 1);
        int counts[9] = {};
        for (const auto &j : t.js) {
          assert(j.c > 0 && j.c <= 8);
          term *= ++counts[j.c];
          if (!j.X())
            term *= 2;
          for (int r = 2; r <= j.d(); ++r)
            term *= r;
        }
        assert(t.k && abs(t.k) < 100000);
        used += term * abs(t.k);
        assert(used < (uint64_t(1) << 62));
        maximum = max(maximum, uint64_t(used));
      }
    }
    return maximum;
  }
  int64_t evaluate(const Word &w, const Term &t, int i) const {
    if (w.b == 2)
      return with_two_marks(w, t, marks[i]);
    Placed p;
    return p.value(w, t);
  }
  void compute(const Word &w, unsigned *out) const {
    auto it = blocks.find(w.profile());
    if (it == blocks.end())
      return;
    const auto &block = it->second;
    size_t k = 0;
    while (k < block.size()) {
      int i = block[k].first;
      int64_t v = 0;
      do {
        v += evaluate(w, block[k++].second, i);
      } while (k < block.size() && block[k].first == i);
      out[i] = (v % P + P) % P;
    }
  }
};

void verify(int threads) {
  int q, n;
  assert(cin >> q >> n);
  assert((q == 5 && n == 20144) || (q == 6 && n == 4622));
  Tests tests(q);
  for (int i = 0; i < n; ++i) {
    int b;
    string row;
    assert(cin >> b >> row);
    tests.insert(b, row);
  }
  cout << "target " << q << " absolute entry bound " << tests.bound() << endl;
  Rank rank(n);
  int odd = 0, counts[3] = {};
  for (int i = 0; i < n;) {
    int m = min(80, n - i);
    vector<int> pivots(m);
    vector<Word> cols;
    for (int j = 0; j < m; ++j) {
      string code;
      assert(cin >> pivots[j] >> code);
      cols.push_back(read_column(code, q));
      ++counts[cols.back().b];
    }
    vector<vector<unsigned>> matrix(m, vector<unsigned>(n));
    atomic<int> next{0};
    vector<thread> pool;
    for (int k = 0; k < threads; ++k)
      pool.emplace_back([&]() {
        for (;;) {
          int j = next++;
          if (j >= m)
            return;
          tests.compute(cols[j], matrix[j].data());
        }
      });
    for (auto &worker : pool)
      worker.join();
    for (int j = 0; j < m; ++j) {
      int p = rank.add(matrix[j].data());
      assert(p >= 0 && p == pivots[j]);
      for (int z : rank.piv)
        odd ^= int(p < z);
    }
    i += m;
    if (i % 800 == 0)
      cerr << "target " << q << " pivots " << i << endl;
  }
  string s;
  assert(!(cin >> s) && rank.total == n && rank.det);
  cout << "columns by marks " << counts[0] << " " << counts[1] << " "
       << counts[2] << endl;
  cout << "rank " << n << " pivot product " << rank.det << " determinant "
       << (odd ? P - rank.det : rank.det) << " mod " << P << endl;
}

int main(int argc, char **argv) {
  assert(argc <= 2);
  if (argc == 2 && string(argv[1]) == "--entries") {
    int q, b;
    string test, code;
    while (cin >> q >> b >> test >> code) {
      Tests sample(q);
      sample.insert(b, test);
      sample.bound();
      auto w = read_column(code, q);
      int64_t v = 0;
      for (auto &t : sample.blocks[w.profile()])
        v += sample.evaluate(w, t.second, 0);
      cout << v << '\n';
    }
    return 0;
  }
  int jobs = argc == 2 ? atoi(argv[1]) : 1;
  assert(1 <= jobs && jobs <= 32);
  verify(jobs);
}
