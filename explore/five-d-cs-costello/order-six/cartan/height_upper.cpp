#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main unused_marked_solver
#include "holder.cpp"
#undef main
#pragma GCC diagnostic pop
#include <unordered_map>

struct Small {
  uint32_t code, xy[6], coef;
};
vector<Small> read(string path) {
  ifstream f(path, ios::binary);
  assert(f);
  vector<Small> v;
  Small a;
  while (f.read((char *)&a, sizeof a))
    v.push_back(a);
  assert(f.eof());
  return v;
}
int main(int argc, char **argv) {
  assert(argc == 5);
  static_assert(sizeof(Small) == 32);
  int endian = 1;
  assert(*reinterpret_cast<char *>(&endian));
  Solver s;
  s.init();
  U b[4][6][6];
  for (auto &row : b)
    for (auto &v : row)
      for (U &j : v)
        cin >> j;
  assert(cin);
  auto A = read(argv[1]), B = read(argv[2]);
  int m = stoi(argv[3]), kind = stoi(argv[4]);
  unordered_map<U, U> cache;
  // The cut at paths 6, 9, 10 can require the other endpoint.
  auto select = [&](U code) {
    if (kind == 1 && m == 11 &&
        (code / 46656 % 6 + code / 10077696 % 6 + code / 60466176 % 6) == 10)
      return 10;
    return m;
  };
  for (auto &x : A)
    for (auto &y : B) {
      U factor = U(x.coef) * y.coef;
      int chosen = select(U(x.code) + y.code);
      for (int r = 0; r < 3; ++r) {
        int i = x.xy[2 * r] + y.xy[2 * r],
            j = x.xy[2 * r + 1] + y.xy[2 * r + 1];
        assert(i + j <= 5);
        U z = b[chosen == r + 9 ? kind : 0][i][j];
        assert(z && ~U(0) / z >= factor);
        factor *= z;
      }
      U &total = cache[U(x.code) + y.code];
      assert(~U(0) - total >= factor);
      total += factor;
    }
  vector<pair<U, U>> vals(cache.begin(), cache.end());
  cache.clear();
  sort(vals.begin(), vals.end());

  W sum = 0;
  U redirected = 0;
  for (size_t i = 0; i < vals.size(); ++i) {
    auto [code, coef] = vals[i];
    int a[12], u = 0, chosen = select(code);
    redirected += chosen != m;
    for (int j = 0; j < 12; ++j) {
      a[j] = 2 + 2 * (code % 6) + 2 * (j >= 9) +
             (j == chosen ? (kind == 1 ? -1 : 1) : 0);
      code /= 6;
      assert(a[j] > 0 && a[j] < 15);
      u += a[j];
    }
    assert(code == 0 && u == 75);
    s.tilt(a);
    s.balance(a);
    auto *best = &s.plans.front();
    double high = 1000;
    for (auto &p : s.plans)
      if (double z = s.trial(p); z < high)
        high = z, best = &p;
    W v = s.certify(*best);
    assert((~W(0) - sum) / coef >= v);
    sum += v * coef;
  }
  cout << vals.size() << " " << redirected << " " << U(sum >> 64) << " "
       << U(sum) << endl;
}
