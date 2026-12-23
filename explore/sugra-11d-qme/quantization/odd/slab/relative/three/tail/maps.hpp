#include "columns.hpp"
using Dims = map<Shape, int>;

Dims dims(int code) {
  ifstream f("dims");
  int k, h, n;
  string x, y;
  Dims out;
  while (f >> k >> h >> x >> y >> n)
    if (k == code && h >= 7) {
      Shape g{3, {}, k % 10, k / 10};
      for (char c : x + y)
        if (c != '-')
          g.x.push_back(c >= 'A' ? c - 'A' + 10 : c - '0');
      assert(g.h() == h && h >= 7 && h <= 9);
      assert(g.l() == int(x.size()) && g.r + g.primary == int(y.size()));
      assert(is_sorted(g.x.begin(), g.x.begin() + g.l()) &&
             is_sorted(g.x.begin() + g.l(), g.x.end()));
      assert(accumulate(g.x.begin(), g.x.end(), 0) == 15);
      assert(n > 0 && out.emplace(g, n).second);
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
    for (int j = i + 1; j < h; j++) {
      Row order{j};
      for (int k = 0; k < h; k++)
        if (k != i && k != j)
          order.push_back(k);
      auto key = [&](int u) {
        return pair((u >= g.l()), g.x[u] + (u == j ? g.x[i] : 0));
      };
      int sg = sign(i + j);
      for (int q = 1; q < h - 1; q++)
        for (int t = q; t && key(order[t]) < key(order[t - 1]); t--) {
          swap(order[t], order[t - 1]);
          sg = -sg;
        }
      Shape src{3, {}, g.r, g.primary};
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
        for (int i = 0; i < 3; i++)
          v[b.U() + i] = w[g.U() + i];
        v[p.pos].p = lin(x.p, y.p, p.z);
        v[p.pos].u = lin(y.u, x.u, dot(y.p, x.u), -md(p.z * dot(x.p, y.u)));
        b.load(v, j);
      }
      b.eval(p.s, mult, res, offset, begin + l, len);
    }
  }
}
