#ifdef STRAND_BYPASS
#include "strand_bypass.hpp"
#endif
// Joint acyclicity of all pencils x+t y. Flows are strictly oriented.
namespace pencil {
int odds[512][512], ratioId[128][128];
int n = 0;
std::pair<int, int> tests[19 * 18];
long long gain, saturated, active;
void init() {
#ifdef STRAND_BYPASS
  bypass::init();
#endif
  int len;
  assert(scanf("%d", &len) == 1 && len == 11025);
  for (int i = 0; i < len; ++i) {
    int x, y, r;
    assert(scanf("%d%d%d", &x, &y, &r) == 3);
    assert(0 <= x && x < 512 && 0 <= y && y < 512 && r >= 0 && r <= 1000000);
    odds[x][y] = r;
  }
  for (int x = 1; x < 128; x++)
    for (int y = 1; y < 128; y++)
      ratioId[x][y] = 64 * __builtin_popcount(x & ~y) +
                      8 * __builtin_popcount(y & ~x) +
                      __builtin_popcount(x & y);
}
void prepare(int c, int d) {
#ifdef STRAND_BYPASS
  bypass::prepare(c, d);
#endif
  int t[19], h[19];
  for (int i = 0; i < 19; ++i) {
    t[i] = (c >> i & 1) ? src[i] : dst[i];
    h[i] = (c >> i & 1) ? dst[i] : src[i];
  }
  n = 0;
  for (int sign : {0, 1}) {
    int reach[14];
    for (int i = 0; i < 14; ++i)
      reach[i] = 1 << i;
    int diff = (c ^ d) ^ (sign ? 0x7ffff : 0);
    for (int i = 0; i < 19; ++i)
      if (!(diff >> i & 1))
        reach[t[i]] |= 1 << h[i];
    for (int k = 0; k < 14; ++k)
      for (int j = 0; j < 14; ++j)
        if (reach[j] >> k & 1)
          reach[j] |= reach[k];
    for (int e = 0; e < 19; ++e)
      if (diff >> e & 1)
        for (int f = 0; f < 19; ++f)
          if (e != f && (diff >> f & 1) && (reach[t[e]] >> t[f] & 1) &&
              (reach[h[f]] >> h[e] & 1)) {
            tests[n++] = {e, f};
          }
  }
}
void price(const Simplex &a, const Simplex &b, int old) {
  int best = old;
  for (int j = 0; j < n; j++) {
    auto [e, f] = tests[j];
    int i = ratioId[a.leg[e]][a.leg[f]], k = ratioId[b.leg[e]][b.leg[f]];
    best = std::max(best, odds[i][k]);
    if (best == 1000000)
      break;
  }
#ifdef STRAND_BYPASS
  bypass::price(a, b, best);
#endif
  gain += best - old;
  saturated += best == 1000000;
  active += best > old;
}
} // namespace pencil
