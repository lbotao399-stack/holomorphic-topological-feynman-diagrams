#include "coupled.hpp"
using Dims = map<Shape, int>;

int low = 4, high = 8;
Dims dims(int d, int r, bool split = true) {
  ifstream f("../high/d" + to_string(d));
  Dims out;
  int l, h, u, n;
  string x, y;
  while (f >> l >> u >> h >> x >> y >> n) {
    if (l != d || u != r || n < 1 || (split && r == 2 && y == "12" && h >= 8) ||
        (split && r == 1 && (y == "1" || y == "2") && h >= 8))
      continue;
    Shape g{d, {}, r};
    for (char c : x + y)
      if (c != '-')
        g.x.push_back(c < 'A' ? c - '0' : c - 'A' + 10);
    assert(g.h() == h);
    int cost = accumulate(g.x.begin() + g.l(), g.x.end(), 0);
    if (cost >= low && cost <= high)
      out[g] = n;
  }

  if (split && r == 2) {
    ifstream t("two.in");
    string kind, part, ordinary;
    int trial;
    while (t >> kind >> part >> ordinary >> trial) {
      if (kind != "d" || ordinary.size() < 6 ||
          !(part == "500" || part == "410" || part == "320"))
        continue;
      Shape s{d, {}, 2, part[1] - '0'};
      for (char c : ordinary)
        s.x.push_back(c - '0');
      s.x.push_back(1);
      s.x.push_back(2);
      assert(s.h() == 8 || s.h() == 9);
      out[s] = trial;
    }
    assert(t.eof());
  }
  if (split && r == 1) {
    ifstream t("one.in");
    string ordinary;
    int trial, flag, y;
    while (t >> flag >> ordinary >> y >> trial) {
      if (ordinary.size() < 7 || y > 2)
        continue;
      Shape s{d, {}, 1, flag};
      for (char c : ordinary)
        s.x.push_back(c - '0');
      s.x.push_back(y);
      assert(s.h() == 8 || s.h() == 9);
      out[s] = trial;
    }
    assert(t.eof());
  }
  assert(!out.empty());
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
  int h = g.h();
  Plans out;

  for (int i = 0; i < g.l(); i++)
    for (int j = i + 1; j < h; j++) {
      int a = g.x[i], b = g.x[j];
      bool hor = j < g.l();
      Row labels, weights;
      if (hor) {
        labels.push_back(j);
        weights.push_back(a + b);
      }
      int s = hor ? sign(i + j) : sign(i + 1);
      for (int l = 0; l < h; l++)
        if (l != i && (!hor || l != j)) {
          labels.push_back(l);
          weights.push_back(g.x[l] + (l == j ? a : 0));
        }
      int split = g.l() - 1;
      for (int t = 1; t < h - 1; t++)
        if (t != split)
          for (int q = t;
               q > (t < split ? 0 : split) && weights[q] < weights[q - 1];
               q--) {
            swap(weights[q], weights[q - 1]);
            swap(labels[q], labels[q - 1]);
            s = -s;
          }
      Shape src{g.d, weights, g.r};
      int pos = int(find(labels.begin(), labels.end(), j) - labels.begin());
      int t = 1;
      while (t <= max(a + 1, b + 1))
        t *= 2;
      assert(t <= 16);
      for (int p = 0; p < t; p++) {
        int z = powp(3, p * 16 / t);
        out[src].push_back(
            {i, j, md(s * inv(md(t)) * powp(inv(z), a + 1)), z, pos, labels});
      }
    }
  return out;
}
void diff(Basis &b, const Shape &g, vector<Action> const &plan, Matrix &res,
          int offset, int begin, int count, const vector<Waves> &waves,
          bool leading = false) {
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
          v[b.k() + i] = w[g.k() + i];
        v[p.pos].p = lin(x.p, y.p, p.z);
        v[p.pos].u = lin(y.u, x.u, dot(y.p, x.u),
                         p.j < g.l() ? -md(p.z * dot(x.p, y.u)) : 0);
        b.load(v, j, leading);
      }
      b.eval(p.s, mult, res, offset, begin + l, len);
    }
  }
}
