#include "waves.hpp"
using Dims = map<Shape, int>;
Dims dims(int d) {
  ifstream f("shape.log");
  Dims out;
  int l, h, n;
  string x;
  while (f >> l >> h >> x >> n) {
    if (l != d)
      continue;
    Shape g{d, {}};
    for (char c : x)
      g.x.push_back(c < 'A' ? c - '0' : c - 'A' + 10);
    assert(g.h() == h);
    out[g] = n;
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
  for (int i = 0; i < h; i++)
    for (int j = i + 1; j < h; j++) {
      int a = g.x[i], b = g.x[j];
      Row labels{j}, weights{a + b};
      int s = sign(i + j);
      for (int l = 0; l < h; l++)
        if (l != i && l != j) {
          labels.push_back(l);
          weights.push_back(g.x[l]);
        }
      for (int l = 1; l < h - 1 && weights[l] < weights[l - 1]; l++) {
        swap(labels[l], labels[l - 1]);
        swap(weights[l], weights[l - 1]);
        s = -s;
      }
      Shape src{g.d, weights};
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
          v[b.k() + i] = w[g.k() + i];
        v[p.pos].p = lin(x.p, y.p, p.z);
        v[p.pos].u = lin(y.u, x.u, dot(y.p, x.u), -md(p.z * dot(x.p, y.u)));
        b.load(v, j);
      }
      b.eval(p.s, mult, res, offset, begin + l, len);
    }
  }
}
int solve(int h, int d) {
  auto all = dims(d);
  map<Shape, int> offsets, tests;
  vector<Basis> b;
  int total = 0, height = 0, tgt = 0;
  for (auto const &[g, n] : all)
    if (g.h() == h) {
      b.emplace_back(g);
      offsets[g] = total;
      b.back().build(n);
      total += n;
    } else if (g.h() == h + 1)
      tgt += n;
  for (auto const &[g, n] : all)
    if (g.h() == h + 1) {
      tests[g] = min(n + 3, int(n * 3.0 * total / tgt) + 9);
      height += tests[g];
    }
  Matrix res(total, height);
  int begin = 0;
  for (auto const &[g, m] : tests) {
    auto plan = plans(g);
    vector<Waves> waves(m);
    for (auto &w : waves)
      w = sample(g);
    for (auto &t : b)
      if (plan.count(t))
        diff(t, g, plan[t], res, offsets[t], begin, m, waves);
    cerr << "diff " << g << " " << m << " " << timer() << endl;
    begin += m;
  }
  int rank = res.rank().size();
  cerr << "time " << timer() << endl;
  cout << "h " << h << " d " << d << " dim " << total << " rank " << rank
       << endl;
  return rank;
}
// First off-diagonal term of the full vector transport on an odd
// relative-degree symbol, evaluated on two equal potentials y.
void cross(Basis &b, const Shape &g, Matrix &res, int offset, int begin,
           int count, const vector<Waves> &waves) {
  assert(g.d == 8 && b.d == 9 && g.h() == 9 && b.h() == 8);
  for (int l = 0; l < count; l += W) {
    int len = min(count - l, W), mult[W];
    for (int i = 0; i < g.h(); i++) {
      if (g.x[i] != 1)
        continue;
      for (int dir = -1; dir <= 1; dir++)
        for (int m = 0; m < 8; m++) {
          int z = powp(3, m * 2);
          for (int j = 0; j < len; j++) {
            auto const &w = waves[l + j];
            auto const &x = w[i];
            auto const &k = w[g.k()].p, &y = w[g.k() + 1].p;
            Waves v;
            for (int ii = 0, t = 0; ii < g.h(); ii++)
              if (ii != i)
                v[t++] = w[ii];
            v[b.k()].p = lin(k, lin(x.p, y, 1, dir), 1, z);
            v[b.k() + 1].p = x.p;
            v[b.k() + 2].p = y;
            mult[j] = dir ? dot(k, x.u) : dot(y, x.u);
            b.load(v, j);
          }
          int scale = sign(i + 1) * inv(8);
          scale = md(scale * inv(8)) *
                  (dir ? -dir * inv(2) * powp(inv(z), 2) : 7 * inv(z));
          b.eval(md(scale), mult, res, offset, begin + l, len);
        }
    }
  }
}
void joint() {
  int m = 2768;
  int h = 8;
  int total = 4738, height = m + 88;
  Matrix res(total, height);
  auto all = dims(8);
  auto odd = dims(9);
  all.insert(odd.begin(), odd.end());
  int offset = 0;
  map<Shape, vector<Waves>> samples;
  for (auto const &[g, n] : all)
    if (g.h() == 9) {
      auto &waves = samples[g];
      waves.resize(g.d == 8 ? m : 88);
      for (auto &w : waves)
        w = sample(g);
    }
  for (auto const &[g, n] : all)
    if (g.h() == h) {
      Basis b(g);
      b.build(n);
      cerr << "built " << g << " " << n << " " << timer() << endl;
      for (auto const &[t, waves] : samples) {
        int begin = t.d == 8 ? 0 : m;
        if (t.d == g.d) {
          auto p = plans(t);
          assert(p.count(g));
          for (int l = 0; l < int(waves.size()); l += 256) {
            vector<Waves> tmp(waves.begin() + l,
                              waves.begin() + min((int)waves.size(), l + 256));
            diff(b, t, p[g], res, offset, begin + l, tmp.size(), tmp);
            cerr << "diff " << g << " " << l + tmp.size() << " " << timer()
                 << endl;
          }
        } else if (t.d < g.d) {
          for (int l = 0; l < int(waves.size()); l += 256) {
            vector<Waves> tmp(waves.begin() + l,
                              waves.begin() + min((int)waves.size(), l + 256));
            cross(b, t, res, offset, begin + l, tmp.size(), tmp);
            cerr << "cross " << g << " " << l + tmp.size() << " " << timer()
                 << endl;
          }
        }
      }
      offset += n;
    }
  assert(offset == total);
  Matrix a(4547, m);
  for (int i = 0; i < 4547; i++)
    copy_n(res.a[i].begin(), m, a.a[i].begin());
  cout << "h 8 d 8 dim 4547 rank " << a.rank().size() << endl;
  cout << "h 8 d 8+9 dim 4738 rank " << res.rank().size() << endl;
  cerr << "time " << timer() << endl;
}

int main(int argc, char **argv) {
  assert(argc == 1 || argc == 3);
  if (argc == 1)
    joint();
  else
    solve(atoi(argv[1]), atoi(argv[2]));
}
