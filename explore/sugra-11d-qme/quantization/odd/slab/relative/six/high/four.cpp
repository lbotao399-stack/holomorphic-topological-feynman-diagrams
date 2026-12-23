#include "../three/maps.hpp"
#ifdef NDEBUG
#error "Assertions are required"
#endif
int solve(int h, int d, int r) {
  auto all = dims(d, r);
  map<Shape, int> offsets, tests;
  vector<Basis> b;
  int total = 0, height = 0, tgt = 0;
  for (auto const &[g, n] : all)
    if (g.h() == h) {
      b.emplace_back(g);
      offsets[g] = total;
      b.back().build(n);
      total += b.back().cols.size();
    } else if (g.h() == h + 1)
      tgt += n;
  for (auto const &[g, n] : all)
    if (g.h() == h + 1) {
      tests[g] =
          h == 8 && high == low
              ? min(n + 8, n * min(150, max(20, 130 * total / tgt)) / 100 + 35)
              : n + 8;
      height += tests[g];
    }
  Matrix res(total, height);
  int begin = 0;
  for (auto const &[g, m] : tests) {
    auto plan = plans(g);
    vector<Waves> waves(m);
    for (auto &w : waves)
      w = sample(g);
    for (auto &t : b)
      if (plan.count(t))
        diff(t, g, plan[t], res, offsets[t], begin, m, waves);
    cerr << "diff " << g << " " << m << " " << timer() << endl;
    begin += m;
  }
  int rank = res.rank().size();
  cerr << "time " << timer() << endl;
  cout << "h " << h << " d " << d << " r " << r << " weights " << low << " "
       << high << " probes " << total << " rank " << rank << endl;
  return rank;
}
int main(int argc, char **argv) {
  assert(argc == 5);
  int h = atoi(argv[1]);
  low = atoi(argv[2]);
  high = atoi(argv[3]);
  assert(h == 7 || h == 8);
  int r = solve(h, 6, 4);
  assert(r == atoi(argv[4]));
}
