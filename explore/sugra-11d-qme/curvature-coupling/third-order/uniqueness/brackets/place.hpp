#pragma once
#include "jets.hpp"
struct Piece {
  Bits put, par;
};
constexpr Bits top = 1ull << 63;
struct Batch {
  Piece x[64];
  int end[32];
  unsigned m;
};
int parity(Bits x) { return __builtin_parityll(x); }
struct Placed {
  Batch slots[N];
  unsigned same[N] = {}, first[N] = {}, odd = 0;
  int n;
  const Term *test;
  const Word *w;
  int64_t sum = 0;
  inline void push(Batch &z, int j, const Slot &t, const Jet &v, int swp,
                   const int *ord) {
    Bits mask = 0, par = 0;
    for (int k = 0; k < t.len(); k++) {
      int digit = k < t.d ? ord[k] : ((k - t.d) ^ (swp & 1)) ? v.q : v.p;
      int a = t.l[k];
      int pos = 5 * a + digit;
      Bits h = 1ull << pos;
      if (mask & h)
        return;
      if (a < w->vol) {
        Bits p = Bits(30u << digit & 31u) << (5 * a);
        swp ^= parity(p & mask) << 1;
        par ^= p;
      }
      mask |= h;
    }
    if (t.X()) {
      Bits h = (31ull ^ (1ull << v.p)) << (5 * t.up);
      if (mask & h)
        return;
      mask |= h;
    }
    if (parity(swp))
      mask |= top; // low bit records skew orientation
    assert(z.end[j + 1] < 64);
    z.x[z.end[j + 1]++] = {mask, par};
  }
  bool prep(int i) {
    auto &t = w->slot[i];
    auto &z = slots[i];
    z.m = 0;
    z.end[0] = 0;
    for (int j = 0; j < n; j++) {
      z.end[j + 1] = z.end[j];
      auto &v = test->js[j];
      if (t.c != v.c)
        continue;
      int ord[5];
      copy_n(v.deriv, t.d, ord);
      do {
        push(z, j, t, v, 0, ord);
        if (!t.X() && t.l[t.d] != t.l[t.d + 1])
          push(z, j, t, v, 1, ord);
      } while (next_permutation(ord, ord + t.d));
      if (z.end[j + 1] != z.end[j])
        z.m |= 1u << j;
    }
    return z.m != 0;
  }
  // carry the sign in bit 63, not an occupied digit
  void dfs(int i, Bits mask, unsigned rem, int64_t coeff) {
    if (i == n) {
      sum += mask & top ? -coeff : coeff;
      return;
    }
    Batch &z = slots[i];
    unsigned can = z.m & rem;
    for (; can; can &= can - 1) {
      int j = __builtin_ctz(can);
      if (rem & first[j])
        continue;
      int64_t f = coeff;
      if ((odd >> j) & 1) {
        if (__builtin_parity(odd & rem & ((1u << j) - 1)))
          f = -f;
      } else
        f *= __builtin_popcount(same[j] & rem);
      for (int k = z.end[j]; k < z.end[j + 1]; k++) {
        Piece y = z.x[k];
        if ((mask & y.put) & ~top)
          continue;
        dfs(i + 1, mask ^ y.put ^ (Bits(parity(mask & y.par)) << 63),
            rem ^ (1u << j), f);
      }
    }
  }
  int64_t value(const Word &W, const Term &T) {
    n = W.n;
    test = &T;
    w = &W;
    assert(n == int(T.js.size()));
    int links = 0;
    for (int i = 0; i < n; i++) {
      const auto &x = T.js[i];
      if (!prep(i))
        return 0;
      if (x.X())
        odd |= 1u << i;
      else {
        for (int h = 0; h < n; h++)
          if (T.js[h] == x)
            same[i] |= 1u << h;
        first[i] = same[i] & ((1u << i) - 1);
      }
      auto &t = W.slot[i];
      if (!t.X() && t.l[t.d] == t.l[t.d + 1])
        links++;
    }
    if (!W.b)
      dfs(0, 0, (1u << n) - 1, 1);
    else {
      int k = 5 * W.vol;
      Bits g = 31ull ^ (1ull << T.a), h = 31ull ^ (1ull << T.b);
      dfs(0, (g | (h << 5)) << k, (1u << n) - 1, 1);
      dfs(0, (h | (g << 5)) << k, (1u << n) - 1, -1);
    }
    return sum * (1 << links) * T.k;
  }
};
