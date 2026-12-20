// Combined minors in the unbalanced positive jet algebra.
#include "driver.hpp"
#ifdef NDEBUG
#error "Assertions are required to check the certificate."
#endif
int main(int argc, char **argv) {
  assert(argc == 1 || argc == 2);
  if (argc == 2 && string(argv[1]) == "--entries") {
    string r, s;
    while (cin >> r >> s) {
      auto test = testDecode(r);
      auto w = wordDecode(s);
      assert(int(test.size()) == w.n + 1 - w.b);
      SampleSet checks(test.size());
      checks.insert(test);
      checks.check_bound();
      int64_t exact = 0;
      for (auto &term : checks.terms[w.profile()]) {
        Placed val;
        exact += val.value(w, term.second);
      }
      cout << exact << endl;
    }
    return 0;
  }
  int threads = argc == 2 ? atoi(argv[1]) : 1;
  assert(threads >= 1 && threads <= 64);
  int m, n, gauge;
  cin >> m >> n >> gauge;
  assert(cin &&
         ((m == 9 && gauge == 16287) || (m == 12 && gauge == 4013) ||
          (m == 13 && gauge == 888) || (m == 10 && gauge == 16076) ||
          (m == 11 && gauge == 10192)) &&
         gauge <= n && n < 18000);
  SampleSet tests(m);
  for (int i = 0; i < n; i++) {
    string code;
    cin >> code;
    assert(cin);
    tests.insert(testDecode(code));
  }
  tests.check_bound();
  Rank rank(n);
  int parity = 0;
  for (int i = 0; i < n;) {
    vector<Word> columns;
    vector<int> pos;
    const int count = min({128, n - i, i < gauge ? gauge - i : n - i});
    for (int l = 0; l < count; l++) {
      int p;
      string w;
      cin >> p >> w;
      assert(cin && p >= 0 && p < n);
      pos.push_back(p);
      columns.push_back(wordDecode(w));
      assert(columns.back().b == int(i < gauge));
      assert(columns.back().n == m - 1 + int(i < gauge));
    }
    vector<vector<unsigned>> values(count, vector<unsigned>(n));
    fillbatch(tests, columns, values, threads);
    for (int l = 0; l < count; l++) {
      int p = rank.add(values[l].data());
      assert(p == pos[l]);
      for (int q : rank.piv)
        parity ^= int(p < q);
    }
    i += count;
    if (i == gauge)
      cout << "length " << m << ", constant-form rank " << i << ", determinant "
           << rank.det << " in pivot order" << endl;
  }
  string token;
  assert(!(cin >> token));
  cout << "combined " << rank.total << ", pivot product " << rank.det
       << ", determinant " << (parity ? P - rank.det : rank.det) << " mod " << P
       << ", bracket lower bound " << n - gauge << endl;
}
