#pragma once
#include "maps.hpp"
// Full alternating expansion of a source carrying one explicit u(v_i).
// The last two nonprimary waves are active for u. A primary wave stays last.
Plans secondaryPlans(const Shape &g) {
  Plans out;
  int h = g.h();
  assert(h == 9 && g.r == 2 && (g.primary == 0 || g.primary == 1));
  for (int i = 0; i < h; i++)
    for (int j = i + 1; j < h; j++)
      for (int m = 7 - g.primary; m < h - g.primary; m++) {
        // Both marked inputs fuse into a single vector. Use it exactly once.
        if (i == m)
          continue;
        Row order{j};
        for (int k = 0; k < h; k++)
          if (k != i && k != j)
            order.push_back(k);
        auto key = [&](int u) {
          return pair((u == m) + 2 * (u >= h - g.primary),
                      g.x[u] + (u == j ? g.x[i] : 0));
        };
        int sg = sign(i + j);
        for (int q = 1; q < h - 1; q++)
          for (int t = q; t && key(order[t]) < key(order[t - 1]); t--) {
            swap(order[t], order[t - 1]);
            sg = -sg;
          }
        assert(order[7 - g.primary] == m);
        if (g.primary)
          assert(order.back() == h - 1);
        Shape src{4, {}, 1, -1, g.primary};
        for (int u : order)
          src.x.push_back(key(u).second);
        int pos = find(order.begin(), order.end(), j) - order.begin();
        int count = 1;
        while (count <= 1 + max(g.x[i], g.x[j]))
          count *= 2;
        assert(count <= 16);
        for (int t = 0; t < count; t++) {
          int z = powp(3, t * 16 / count);
          out[src].push_back({i, j,
                              md(sg * inv(count) * powp(inv(z), g.x[i] + 1)), z,
                              pos, order});
        }
      }
  return out;
}
struct ProbeSec {
  mt19937 rng;
  ProbeSec(string code) : rng(19263 + stoi(code)) {}
  Waves next() {
    Waves w{};
    for (int i = 0; i < 9; i++) {
      auto &v = w[i];
      do {
        for (int j = 0; j < 4; j++)
          v.p[j] = rng() % P;
        for (int j = 0; j < 3; j++)
          v.u[j] = rng() % P;
        v.u[3] = (i >= 7);
        int j = 0;
        while (j < 3 && !v.p[j])
          j++;
        if (j == 3)
          v.p[j = 0] = 1;
        v.u[j] = md(v.u[j] - dot(v.p, v.u) * inv(v.p[j]));
        assert(!dot(v.p, v.u));
      } while (v.u == Vec{});
    }
    w[9].p = {0, 0, 0, 1, 0};
    w[10].p = {0, 0, 0, 0, 1};
    return w;
  }
};
