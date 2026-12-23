#include "coupled.hpp"
using Dims = map<Shape, int>;

Dims dims(int primary) {
  ifstream f("../secondary");
  Dims out;
  int r, s, h, n;
  string x, z, y;
  while (f >> r >> s >> h >> x >> z >> y >> n)
    if (r == primary) {
      Shape g{4, {}, s == 3 ? 0 : s, s == 3 ? 3 : -1, primary};
      for (char c : x + z + y)
        if (c != '-')
          g.x.push_back(c >= 'A' ? 10 + c - 'A' : c - '0');
      assert(g.h() == h);
      out[g] = n;
    }
  assert(f.eof() && !out.empty());
  return out;
}
struct Action {
  int i, j, s, z, pos;
  Row order;
};
using Plans = map<Shape, vector<Action>>;
int powp(int base, int exp) {
  int x = 1;
  for (int i = 0; i < exp; i++)
    x = md(x * base);
  return x;
}
Plans plans(const Shape &g) {
  Plans out;
  int h = g.h();
  for (int i = 0; i < g.l(); i++)
    for (int j = i + 1; j < (g.flag == 4 ? g.l() : h); j++) {
      Row order{j};
      for (int k = 0; k < h; k++)
        if (k != i && k != j)
          order.push_back(k);
      auto key = [&](int u) {
        return pair(g.flag == 4 ? (u >= g.l() ? 1 + u : 0)
                                : (u >= g.l()) + (u >= h - g.primary),
                    g.x[u] + (u == j ? g.x[i] : 0));
      };
      int sg = sign(i + j);
      for (int q = 1; q < h - 1; q++)
        for (int t = q; t && key(order[t]) < key(order[t - 1]); t--) {
          swap(order[t], order[t - 1]);
          sg = -sg;
        }
      Shape src{4, {}, g.r, g.flag, g.primary};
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
void diff(Basis &b, const Shape &g, vector<Action> const &plan, Matrix &res,
          int offset, int begin, int count, const vector<Waves> &waves) {
  for (int l = 0; l < count; l += W) {
    int len = min(count - l, W);
    int mult[W];
    fill(mult, mult + W, 1);
    for (auto const &p : plan) {
      for (int j = 0; j < len; j++) {
        auto const &w = waves[l + j];
        auto const &x = w[p.i], &y = w[p.j];
        Waves v;
        for (int i = 0; i < b.h(); i++)
          v[i] = w[p.order[i]];
        for (int i = 0; i < 2; i++)
          v[b.U() + i] = w[g.U() + i];
        v[p.pos].p = lin(x.p, y.p, p.z);
        v[p.pos].u = lin(y.u, x.u, dot(y.p, x.u), -md(p.z * dot(x.p, y.u)));
        b.load(v, j);
      }
      b.eval(p.s, mult, res, offset, begin + l, len);
    }
  }
}
