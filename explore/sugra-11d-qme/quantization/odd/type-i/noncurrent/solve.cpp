#include "waves.hpp"
using Dims = map<Shape, int>;
Dims dims(int r) {
  Dims out;
  ifstream f("b" + to_string(r));
  int d, h, n;
  string x, b;
  while (f >> d >> h >> x >> b >> n) {
    Shape g{d, {}, {}};
    for (char a : x)
      if (a != '-')
        g.x.push_back(a - '0');
    for (char a : b)
      if (a != '-')
        g.b.push_back(a - '0');
    assert(h == g.h() && r == g.r());
    out[g] = n;
  }
  assert(!out.empty());
  return out;
}
// Modes 0,1,2,3 respectively give a bracket, form action, gauge action,
// and gravitational substitution. The target jets are ordered by weight.
struct Action {
  int i, j, s, mode, z;
  Row order;
};
using Plans = map<Shape, vector<Action>>;
int powp(int base, int exp) {
  int x = 1;
  for (int i = 0; i < exp; i++)
    x = md(x * base);
  return x;
}
Plans plans(const Shape &g, bool cross) {
  int h = g.h(), k = g.k();
  Plans out;
  for (int i = 0; i < h; i++) {
    int a = g.x[i];
    auto add = [&](Row labels, Row w, int j, int mode, int d, int s, int e,
                   int top) {
      int split = h - 1 - (mode == 3);
      for (int l = 1; l < k - 1; l++)
        if (l != split)
          for (int t = l; t > (l < split ? 0 : split) && w[t] < w[t - 1]; t--) {
            swap(w[t], w[t - 1]);
            swap(labels[t], labels[t - 1]);
            s = -s;
          }
      Shape src{d, Row(w.begin(), w.begin() + split),
                Row(w.begin() + split, w.end())};
      // Use enough roots to isolate the desired coefficient exactly.
      assert(e >= 0 && e <= top);
      int t = 1;
      while (t <= max(e, top - e))
        t *= 2;
      assert(t <= 16);
      for (int p = 0; p < t; p++) {
        int z = powp(3, p * 16 / t);
        out[src].push_back(
            {i, j, md(s * inv(md(t)) * powp(inv(z), e)), mode, z, labels});
      }
    };
    for (int j = i + 1; j < k; j++) {
      Row labels, w;
      bool bracket = j < h;
      if (bracket) {
        labels.push_back(j);
        w.push_back(a + g.x[j]);
      }
      for (int l = 0; l < k; l++)
        if (l != i && (!bracket || l != j)) {
          labels.push_back(l);
          w.push_back((l < h ? g.x[l] : g.b[l - h]) + (l == j ? a : 0));
        }
      int top = bracket ? a + g.x[j] + 2 : a + g.b[j - h] + 1;
      add(labels, w, j, bracket ? 0 : 1, g.d, bracket ? sign(i + j) : -sign(i),
          a + 1, top);
    }
    if (cross)
      for (int j = i + 1; j < h; j++) {
        Row labels, w;
        for (int l = 0; l < h; l++)
          if (l != i && l != j) {
            labels.push_back(l);
            w.push_back(g.x[l]);
          }
        labels.push_back(j);
        w.push_back(a + g.x[j] - 2);
        for (int l = h; l < k; l++) {
          labels.push_back(l);
          w.push_back(g.b[l - h]);
        }
        add(labels, w, j, 3, g.d, sign(i + j + h - 2), a + 1, a + g.x[j]);
      }
    if (cross)
      for (int d = g.d + 2; d <= 7; d += 2) {
        int delta = d - g.d;
        if (a != delta - 1 && a != delta)
          continue;
        bool scalar = a == delta - 1;
        for (int j = scalar ? 0 : k; j <= (scalar ? k - 1 : k); j++) {
          if (j == i)
            continue;
          if (scalar && (j < h ? g.x[j] == 1 : g.b[j - h] == 0))
            continue;
          Row labels, w;
          for (int l = 0; l < k; l++)
            if (l != i) {
              labels.push_back(l);
              w.push_back((l < h ? g.x[l] : g.b[l - h]) - (l == j ? 1 : 0));
            }
          int sg = (scalar ? 1 : -1) * sign(i) * inv(powp(2, delta));
          add(labels, w, j, 2, d, sg, a + 1, d);
        }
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
        auto const &x = w[p.i];
        auto const &y = w[p.j];
        Waves v;
        for (int i = 0; i < b.k(); i++)
          v[i] = w[p.order[i]];
        v[b.k()] = w[g.k()];
        if (p.mode != 2) {
          int k =
              int(find(p.order.begin(), p.order.end(), p.j) - p.order.begin());
          v[k].p = lin(x.p, y.p, p.z);
          if (!p.mode)
            v[k].u = lin(y.u, x.u, dot(y.p, x.u), -md(p.z * dot(x.p, y.u)));
          else if (p.mode == 1)
            v[k].u = lin(y.u, y.p, dot(y.p, x.u), -dot(y.u, x.u));
          else
            v[k].u = lin(y.p, {}, md(p.z * dot(y.p, x.u) * dot(x.p, y.u)), 0);
          mult[j] = 1;
        } else {
          v[b.k()].p = lin(x.p, w[g.k()].p, p.z);
          mult[j] = dot(x.u, y.p);
        }
        b.load(v, j);
      }
      b.eval(p.s, mult, res, offset, begin + l, len);
    }
  }
}
int samples(const Shape &g, int n) {
  if (!getenv("FULL") && g.h() + g.r() == 8 && g.d == 3 && g.r() < 2) {
    if (g.r() == 0)
      return n * 37 / 100 + 16;
    return n * 50 / 100 + 16;
  }
  return n + 3;
}
int solve(int r, int h, int d, int end) {
  auto all = dims(r);
  for (int j = r + 1; j <= end; j++) {
    auto add = dims(j);
    all.insert(add.begin(), add.end());
  }
  map<Shape, int> offsets;
  vector<Basis> b;
  int total = 0, height = 0;
  for (auto const &[g, n] : all)
    if (!d || g.d == d) {
      if (g.h() + g.r() == h + r) {
        b.emplace_back(g);
        offsets[g] = total;
        b.back().build(n);
        total += n;
      }
      if (g.h() + g.r() == h + r + 1)
        height += samples(g, n);
    }
  Matrix res(total, height);
  int begin = 0;
  for (auto const &[g, n] : all)
    if ((!d || g.d == d) && g.h() + g.r() == h + r + 1) {
      auto plan = plans(g, !d);
      int m = samples(g, n);
      vector<Waves> waves(m);
      for (auto &w : waves)
        w = sample(g);
      for (auto &t : b)
        if (plan.count(t))
          diff(t, g, plan[t], res, offsets[t], begin, m, waves);
      cerr << "diff " << g << " " << n << " " << timer() << endl;
      begin += m;
    }
  auto ranks = res.rank();
  int rank = int(ranks.size());
  cerr << "time " << timer() << endl;
  cout << "r " << r << "-" << end << " h+r " << h + r << " d " << d << " dim "
       << total << " rank " << rank << endl;
  return rank;
}
int main(int argc, char **argv) {
  assert(argc == 4 || argc == 5);
  int r = atoi(argv[1]), h = atoi(argv[2]), d = atoi(argv[3]);
  solve(r, h, d, argc == 5 ? atoi(argv[4]) : r);
}
