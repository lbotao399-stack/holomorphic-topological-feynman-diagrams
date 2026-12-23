#pragma once
#include "stream.hpp"
int triple(const Vec &a, const Vec &b, const Vec &c) {
  return md(a[2] * det(b, c) + b[2] * det(c, a) + c[2] * det(a, b));
}
void generic_load(Basis &b, const Waves &q, const Waves &v, int j) {
  int h = b.h(), size = 1 << h;
  b.load(q, j);
  for (int i = 0; i < h; i++) {
    for (int r = 0; r < h; r++)
      b.tab[size * 2 + 8 * i + r].v[j] = logs.L[pair5(v[i], q[r])];
    for (int r = 0; r < i; r++)
      for (int t = 0; t < r; t++)
        b.tab[size + (1 << i) + (1 << r) + (1 << t)].v[j] =
            logs.L[triple(v[t], v[r], v[i])];
  }
}
struct GenericPerm {
  int sign;
  array<int, 8> pos;
  array<short, 256> mask{};
};
vector<GenericPerm> generic_perms(const Shape &b) {
  int h = b.h();
  auto y = b.whole();
  vector<GenericPerm> out;
  Row p(h);
  auto f = [&](auto &&self, int i, int used) -> void {
    if (i == h) {
      auto &v = out.emplace_back();
      v.sign = parity(p);
      copy(p.begin(), p.end(), v.pos.begin());
      for (int m = 1; m < (1 << h); m++) {
        int k = __builtin_ctz(m), rem = m ^ (1 << k);
        int a = rem ? v.mask[rem] : 1;
        int mask = rem ? abs(a) : 0;
        int s = sign(__builtin_popcount(mask & ((1 << p[k]) - 1)));
        v.mask[m] = s * (a < 0 ? -1 : 1) * (mask | (1 << p[k]));
      }
    } else
      for (int j = 0; j < h; j++)
        if (!(used >> j & 1) && b.x[i] == y[j]) {
          p[i] = j;
          self(self, i + 1, used | (1 << j));
        }
  };
  f(f, 0, 0);
  return out;
}
Column generic_column(Basis &b, const vector<GenericPerm> &perms,
                      const Descriptor &d) {
  assert(!b.r && !b.q);
  int size = 1 << b.h();
  auto &f = b.forms[d.pat];
  vector<pair<array<uint16_t, 12>, int>> terms;
  terms.reserve(perms.size());
  for (auto &v : perms) {
    array<uint16_t, 12> raw{};
    int n = 0, s = v.sign;
    auto add = [&](int a, int bias = 0) {
      int m = v.mask[a];
      if (m < 0)
        s = -s;
      raw[n++] = abs(m) + bias;
    };
    for (int k : d.masks)
      if (k)
        add(k);
    for (int j = 2; j < b.p + 2; j++) {
      int a = 0;
      for (int i : f.groups[j])
        a |= 1 << i;
      add(a, size);
    }
    for (int i : f.free)
      raw[n++] = 2 * size + 8 * v.pos[i] + v.pos[d.pairs[i]];
    assert(n == b.h() + 4 - b.p);
    sort(raw.begin(), raw.begin() + n);
    terms.push_back({raw, s});
  }
  sort(terms.begin(), terms.end());
  Column out;
  for (int i = 0; i < int(terms.size());) {
    int j = i, s = 0;
    while (j < int(terms.size()) && terms[i].first == terms[j].first)
      s += terms[j++].second;
    auto raw = terms[i].first;
    i = j;
    if (!md(s))
      continue;
    int n = b.h() + 4 - b.p;
    Term t{};
    for (int k = 0; k < 4; k++) {
      int a = n * k / 4, l = n * (k + 1) / 4 - a;
      t.id[k] = b.pack(raw.data() + a, l, k ? 0 : logs.L[md(s)]);
    }
    out.push_back(t);
  }
  return out;
}
struct Probe {
  Waves q, v;
};
Probe random_probe(const Shape &g, int marks) {
  Probe a{};
  a.q = sample(g);
  for (int i = 0; i < g.h(); i++) {
    auto &v = a.v[i];
    auto &q = a.q[i];
    v[2] = (i >= g.h() - marks) ? 1 : 0;
    int j = q[0] ? 0 : 1;
    v[1 - j] = gen() % P;
    v[j] = md(-inv(q[j]) * pair5(v, q));
    assert(!pair5(v, q));
  }
  return a;
}
using Fusion = map<Row, vector<Action>>;
Fusion full_plans(const Row &g) {
  Fusion f;
  int h = g.size();
  for (int i = 0; i < h; i++)
    for (int j = i + 1; j < h; j++) {
      Row a{j};
      for (int l = 0; l < h; l++)
        if (l != i && l != j)
          a.push_back(l);
      auto order = [&](int k) { return k == j ? g[i] + g[j] : g[k]; };
      int s = sign(i + j);
      for (int k = 1; k < h - 1; k++)
        for (int t = k; t > 0 && order(a[t]) < order(a[t - 1]); t--) {
          swap(a[t], a[t - 1]);
          s = -s;
        }
      Row t;
      for (int k : a)
        t.push_back(order(k));
      int count = 1;
      while (count <= 1 + max(g[i], g[j]))
        count *= 2;
      assert(count <= 16);
      for (int k = 0; k < count; k++) {
        int z = powp(3, k * 16 / count);
        f[t].push_back({i, j, md(s * inv(count) * powp(inv(z), g[i] + 1)), z,
                        int(find(a.begin(), a.end(), j) - a.begin()), a});
      }
    }
  return f;
}
Probe full_fuse(const Probe &a, const Action &p) {
  Probe b{};
  for (int j = 0; j < (int)p.order.size(); j++) {
    b.q[j] = a.q[p.order[j]];
    b.v[j] = a.v[p.order[j]];
  }
  b.q[p.pos] = fused(a.q[p.i], a.q[p.j], p.z);
  int x = pair5(a.q[p.j], a.v[p.i]), y = md(-p.z * pair5(a.q[p.i], a.v[p.j]));
  for (int r = 0; r < 5; r++)
    b.v[p.pos][r] = md(x * a.v[p.j][r] + y * a.v[p.i][r]);
  assert(!pair5(b.v[p.pos], b.q[p.pos]));
  return b;
}
void eval_full(Basis &b, const vector<Action> &acts, const vector<Probe> &test,
               Matrix &out, int start) {
  int count = test.size();
  for (auto &a : acts)
    for (int at = 0; at < count; at += W) {
      int n = min(count - at, W), mult[W];
      fill_n(mult, W, 1);
      for (int j = 0; j < n; j++) {
        auto f = full_fuse(test[at + j], a);
        generic_load(b, f.q, f.v, j);
      }
      b.eval(a.s, mult, out, start, at, n);
    }
}
