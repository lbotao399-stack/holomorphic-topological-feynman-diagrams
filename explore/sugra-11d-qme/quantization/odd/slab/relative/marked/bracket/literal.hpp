#pragma once
Vec unit(int i) {
  Vec a{};
  a[i] = 1;
  return a;
}
Waves vectors(const Shape &g, const Waves &w) {
  Waves out{};
  for (int i = 0; i < g.h(); i++) {
    if (!g.group(i))
      out[i] = {md(-w[i][1]), w[i][0], 0, 0, 0};
    else {
      out[i] = unit(g.group(i) + 1);
      int j = w[i][0] ? 0 : 1;
      out[i][j] = md(-pair5(out[i], w[i]) * inv(w[i][j]));
    }
    assert(!pair5(out[i], w[i]));
  }
  return out;
}
int scalar(const Waves &w, const Row &perm, int mask, vector<Vec> x = {}) {
  int n = __builtin_popcount(mask);
  if (x.empty())
    for (int j = 0; j < n; j++)
      x.push_back(unit(j));
  assert(n == int(x.size()));
  Row slots;
  for (int m = mask; m; m &= m - 1)
    slots.push_back(perm[__builtin_ctz(m)]);
  int A[5][5];
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      A[i][j] = pair5(w[slots[i]], x[j]);
  Row p(n);
  iota(p.begin(), p.end(), 0);
  int sum = 0;
  do {
    int v = parity(p);
    for (int j = 0; j < n; j++)
      v *= A[j][p[j]];
    sum += v;
  } while (next_permutation(p.begin(), p.end()));
  return md(sum);
}
int literal(const Basis &b, const Descriptor &d, const Row &orders,
            const Waves &w, const Waves &x) {
  int total = 0;
  auto &form = b.forms[d.pat];
  Row perm(b.h());
  auto walk = [&](auto &&self, int i, int used) -> void {
    if (i < b.h()) {
      for (int j = 0; j < b.h(); j++)
        if (!(used >> j & 1) && orders[j] == b.x[i]) {
          perm[i] = j;
          self(self, i + 1, used | (1 << j));
        }
      return;
    }
    int pref = parity(perm);
    for (int i : form.free)
      pref = md(pref * pair5(w[perm[d.pairs[i]]], x[perm[i]]));
    if (!pref)
      return;
    // In the four-index calculation the dual of the fixed volume
    // identifies the exterior argument with the first vector.
    for (int i = 0; i < 3; i++) {
      pref = md(pref * scalar(w, perm, d.masks[i]));
      if (!pref)
        return;
    }
    if (MARK && form.mark < 0)
      pref = md(pref * scalar(w, perm, d.masks[3 + b.p]));
    int pos[] = {0, 0, 0, 3 + b.q, 3 + b.r, 3};
    for (auto &group : form.groups) {
      vector<Vec> values;
      if (group[0] == form.mark)
        values.push_back(unit(0));
      for (int j : group)
        values.push_back(x[perm[j]]);
      int degree = values.size();
      assert(3 <= degree && degree <= 5);
      int mask = d.masks[pos[degree]++];
      pref = md(pref * scalar(w, perm, mask, values));
      if (!pref)
        return;
    }
    total = md(total + pref);
  };
  walk(walk, 0, 0);
  return total;
}
int direct(const Basis &b, const Shape &g, const Waves &w) {
  Waves x = vectors(g, w);
  int sum = 0;
  for (int i = 0; i < g.h(); i++)
    for (int j = i + 1; j < g.h(); j++) {
      Row orders{g.x[i] + g.x[j]};
      Waves mom{}, vec{};
      for (int k = 0; k < g.h(); k++)
        if (k != i && k != j) {
          mom[orders.size()] = w[k];
          vec[orders.size()] = x[k];
          orders.push_back(g.x[k]);
        }
      if (!is_permutation(orders.begin(), orders.end(), b.x.begin()))
        continue;
      for (int z = 1; z < P; z++) {
        mom[0] = fused(w[i], w[j], z);
        for (int a = 0; a < 5; a++)
          vec[0][a] =
              md(pair5(w[j], x[i]) * x[j][a] - z * pair5(w[i], x[j]) * x[i][a]);
        assert(!pair5(mom[0], vec[0]));
        int value = literal(b, b.desc[0], orders, mom, vec);
        sum = md(sum + sign(i + j) * powp(inv(z), g.x[i] + 1) * value);
      }
    }
  return md(sum * inv(P - 1));
}
