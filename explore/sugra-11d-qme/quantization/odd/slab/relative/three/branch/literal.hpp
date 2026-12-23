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
          if ((b.group(i) == 3) != bool(x[j][4]))
            continue;
          perm[i] = j;
          self(self, i + 1, used | (1 << j));
        }
      return;
    }
    int pref = parity(perm);
    for (int i = b.h() - b.r; i < b.h(); i++)
      pref = md(pref * x[perm[i]][4]);
    for (int i : form.free)
      pref = md(pref * pair5(w[perm[d.pairs[i]]], x[perm[i]]));
    if (!pref)
      return;
    for (int i = 0; i < 3; i++) {
      pref = md(pref * scalar(w, perm, d.masks[i]));
      if (!pref)
        return;
    }
    if (!b.p) {
      total = md(total + pref * scalar(w, perm, d.masks[3]));
      return;
    }
    auto aux = [&](int swap) {
      int prod = 1, k = 0, U = 3 + b.q, V = 3;
      for (auto &g : form.groups) {
        bool hasV = b.group(g.back()) == 2;
        int count = 3 + hasV - int(g.size());
        vector<Vec> values;
        for (int i = 0; i < count; i++)
          values.push_back(unit((k++) ^ swap));
        for (int j : g)
          values.push_back(x[perm[j]]);
        int mask = d.masks[hasV ? V++ : U++];
        prod = md(prod * scalar(w, perm, mask, values));
        if (!prod)
          return 0;
      }
      assert(k == 2);
      return prod;
    };
    total = md(total + pref * md(aux(0) - aux(1)) * inv(2));
    // A split pair of auxiliary vectors uses the full antisymmetrization.
    bool split = false;
    for (auto &g : form.groups)
      if (3 + (b.group(g.back()) == 2) - int(g.size()) == 1)
        split = true;
    if (split)
      total = md(total + pref * md(aux(0) - aux(1)) * inv(2));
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
