#pragma once
#include "basis.hpp"
#include "product.hpp"
struct Action {
  int i, j, s, z, pos;
  Row order;
};
int powp(int a, int n) {
  int x = 1;
  for (int i = 0; i < n; i++)
    x = md(x * a);
  return x;
}
using Plans = map<Shape, vector<Action>>;
Plans plans(const Shape &g) {
  Plans out;
  int h = g.h();
  for (int i = 0; i < g.n(); i++)
    for (int j = i + 1; j < h; j++) {
      Row order{j};
      for (int k = 0; k < h; k++)
        if (k != i && k != j)
          order.push_back(k);
      auto key = [&](int u) {
        return pair(g.group(u), g.x[u] + (u == j ? g.x[i] : 0));
      };
      int sg = sign(i + j);
      for (int a = 1; a < h - 1; a++)
        for (int b = a; b && key(order[b]) < key(order[b - 1]); b--) {
          swap(order[b], order[b - 1]);
          sg = -sg;
        }
      Shape src{g.r, g.p, g.q, {}};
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
void diff(Basis &b, const vector<Action> &actions, Matrix &res,
          const vector<Waves> &waves) {
  int count = waves.size();
  for (int l = 0; l < count; l += W) {
    int len = min(count - l, W);
    int mult[W];
    for (auto &p : actions) {
      for (int j = 0; j < len; j++) {
        const auto &w = waves[l + j];
        Waves q;
        for (int t = 0; t < b.h(); t++)
          q[t] = w[p.order[t]];
        q[p.pos] = fused(w[p.i], w[p.j], p.z);
        mult[j] = det(w[p.i], w[p.j]);
        b.load(q, j);
      }
      b.eval(p.s, mult, res, 0, l, len);
    }
  }
}
auto level(const Shape &s) {
  return tuple(s.weight(3) + s.weight(1) + s.weight(2), s.weight(3),
               s.weight(2), Row(s.x.begin() + s.n(), s.x.end()));
}
bool possible(const Shape &b, const Shape &t) {
  if (b.r != t.r || b.p != t.p || b.q != t.q || b.h() != t.h())
    return false;
  if (b == t)
    return true;
  if (b.whole() != t.whole())
    return false;
  if (level(b) <= level(t))
    return false;
  for (int i = b.n(); i < b.h() - b.r; i++)
    if (i >= b.n() + b.p && b.x[i] < t.x[i])
      return false;
  Row x(b.x.begin() + b.n(), b.x.end() - b.r),
      y(t.x.begin() + t.n(), t.x.end() - t.r);
  sort(x.begin(), x.end());
  sort(y.begin(), y.end());
  for (int i = 0; i < int(x.size()); i++)
    if (x[i] < y[i])
      return false;
  return true;
}
bool reassign(const Basis &b, const Shape &t, Basis &v) {
  assert(possible(b, t) && b != t);
  vector<vector<Perm>> options;
  bool any = false;
  for (auto &f : b.forms) {
    options.push_back(f.perms(b, t));
    any |= !options.back().empty();
  }
  if (!any)
    return false;
  v.cols.reserve(b.cols.size());
  for (auto &d : b.desc)
    v.cols.push_back(v.expand(d, options[d.pat]));
  v.actions.clear();
  v.ids.clear();
  return true;
}
