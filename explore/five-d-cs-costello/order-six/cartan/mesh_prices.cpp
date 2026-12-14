// Apply the same five exact inequalities as riesz.cpp to the merged
// positive or negative terms. Each input exponent is the power before taking
// dlog.
#include "riesz.cpp"
#include <cstdlib>
#include <vector>

int main(int argc, char **argv) {
  assert(argc >= 2 + 8 && argc <= 2 + 11);
  riesz::init(argv[1]);
  vector<pair<int, int>> H;
  for (int k = 2; k < argc; k++) {
    int i = atoi(argv[k]);
    assert(0 <= i / 10 && i / 10 < i % 10 && i % 10 < 6);
    H.push_back({i / 10, i % 10});
  }
  assert(is_sorted(H.begin(), H.end()) &&
         adjacent_find(H.begin(), H.end()) == H.end());
  for (int i = 0; i < 6; i++)
    H.emplace_back(i, 6);
  int64_t a[2], p = 0, n = 0, u = 0, v = 0;
  while (fread(a, sizeof(a), 1, stdin) == 1) {
    auto key = a[0], c = a[1];
    assert(key > 0 && c && c > -(1LL << 61) && c < (1LL << 61));
    if (c > 0) {
      p++;
      u += c;
    } else {
      n++;
      v -= c;
    }
#ifdef POSITIVE
    if (c < 0)
      continue;
#else
    if (c > 0)
      continue;
#endif
    riesz::Matrix L = {};
    for (auto [i, j] : H) {
      int x = 1 + (key & 7);
      L[i][j] = L[j][i] = x * riesz::scale;
      key >>= 3;
    }
    assert(!key);
    if (!riesz::add(L, abs(c))) {
      fprintf(stderr, "unpriced %ld %ld\n", a[0], a[1]);
      abort();
    }
  }
  assert(feof(stdin));
  printf("1 %ld %ld %ld %ld %ld ", u + v, p, n, u, v);
  riesz::report();
}
