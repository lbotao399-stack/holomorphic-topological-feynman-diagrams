// Bypass relation between directed voltage drops.
namespace bypass {
using Bits = unsigned;
struct Clique {
  Bits x, y;
};
Clique family[19 * 64 * 64];
int n;
void nesting(int c, Bits *contained) {
  int a[19], b[19];
  Bits reach[14];
  for (int i = 0; i < 14; ++i)
    reach[i] = 1u << i;
  for (int i = 0; i < 19; ++i) {
    a[i] = (c >> i & 1) ? src[i] : dst[i];
    b[i] = (c >> i & 1) ? dst[i] : src[i];
    reach[a[i]] |= 1u << b[i];
  }
  for (int v = 0; v < 14; ++v)
    for (int j = 0; j < 14; ++j)
      if (reach[j] >> v & 1)
        reach[j] |= reach[v];
  for (int e = 0; e < 19; ++e) {
    contained[e] = 0;
    for (int f = 0; f < 19; ++f)
      if (e != f && (reach[a[e]] >> a[f] & 1) && (reach[b[f]] >> b[e] & 1))
        contained[e] |= 1u << f;
  }
}
int bit(Bits m) { return __builtin_ctz(m); }
void prepare(int c, int d) {
  Bits x[19], y[19], f[19] = {}, e[19] = {};
  nesting(c, x);
  nesting(d, y);
  for (int i = 0; i < 19; ++i)
    for (Bits m = x[i]; m; m &= m - 1) {
      int j = bit(m);
      if (y[j] >> i & 1) {
        e[j] |= 1u << i;
        f[i] |= 1u << j;
      }
    }
  n = 0;
  for (int j = 0; j < 19; ++j) {
    assert(__builtin_popcount(e[j]) <= 6 && __builtin_popcount(f[j]) <= 6);
    for (Bits E = e[j]; E; E = (E - 1) & e[j]) {
      Bits common = (1u << 19) - (2u << j);
      for (Bits m = E; m; m &= m - 1)
        common &= f[bit(m)];
      for (Bits J = common;; J = (J - 1) & common) {
        family[n++] = {E, J | (1u << j)};
        if (!J)
          break;
      }
    }
  }
}
Bits profile(const Simplex &s, Bits upper, Bits lower, Bits &pole,
             Bits &range) {
  Bits main = 0;
  for (Bits m = upper; m; m &= m - 1) {
    Bits u = s.leg[bit(m)];
    assert(!(main & u));
    main |= u;
  }
  Bits count[7] = {};
  for (Bits m = lower; m; m &= m - 1) {
    Bits data = s.leg[bit(m)];
    assert(!(main & data));
    for (Bits u = data; u; u &= u - 1)
      count[bit(u)]++;
  }
  Bits code = __builtin_popcount(main);
  for (auto c : count)
    if (c)
      code += 1u << (3 * c);
  pole = main;
  range = 0;
  for (Bits m = lower; m; m &= m - 1)
    range |= s.leg[bit(m)];
  return code;
}
int mapping[1 << 21]{}, last = 0;
int odds[1710][1710]{};
long long gain, packed, active;
int idx(int v) {
  assert(v > 0 && v < (1 << 21));
  if (!mapping[v])
    mapping[v] = ++last;
  assert(last < 1710);
  return mapping[v];
}
#ifdef STRAND_CONDITION
#include "strand_condition.hpp"
#endif
void init() {
  int t;
  assert(scanf("%d", &t) == 1 && t > 0);
  while (t--) {
    int a, b, p;
    assert(scanf("%d%d%d", &a, &b, &p) == 3);
    int i = idx(a), j = idx(b);
    assert(!odds[i][j] && 0 <= p && p < 1000000);
    odds[i][j] = odds[j][i] = p + 1;
  }
#ifdef STRAND_CONDITION
  condition::init();
#endif
}
struct Event {
  Bits forbidden;
  int p;
};
void price(const Simplex &a, const Simplex &b, int old) {
#ifdef STRAND_CONDITION
  int choice = -1, top = 0;
#endif
  Event list[512];
  int l = 0;
  assert(n <= 512);
  for (int j = 0; j < n; j++) {
    Bits u, v, w, z;
    auto [E, F] = family[j];
    auto x = profile(a, E, F, u, v), y = profile(b, F, E, w, z);
    int p = odds[mapping[x]][mapping[y]] - 1;
    assert(p >= 0);
    if (!p)
      continue;
#ifdef STRAND_CONDITION
    if (p > top) {
      choice = j;
      top = p;
    }
#endif
    Bits mask = u | (v << 7) | (w << 14) | (z << 21);
    int k = l++;
    while (k && list[k - 1].p < p) {
      list[k] = list[k - 1];
      --k;
    }
    list[k] = {mask, p};
  }
  int best = l ? std::max(old, list[0].p) : old;
  gain += best - old;
  int saved = best;
  for (int i = 0; i < l; i++) {
    auto [used, p] = list[i];
    for (int k = 0; k < l; k++)
      if (!(used & list[k].forbidden)) {
        used |= list[k].forbidden;
        p += int((1000000LL - p) * list[k].p / 1000000);
      }
    best = std::max(best, p);
  }
#ifdef STRAND_CONDITION
  if (choice >= 0 && condition::matrix)
    condition::update(a, b, family[choice], top, best);
#endif
  active += best > old;
  packed += best - saved;
}
} // namespace bypass
