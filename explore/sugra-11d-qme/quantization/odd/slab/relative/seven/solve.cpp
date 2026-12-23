#include "../waves.hpp"
using Dims = map<Shape, int>;

Dims dims(int d, int r) {
  ifstream f("samples.in");
  Dims out;
  int l, h, u, n;
  string x, y;
  while (f >> l >> u >> h >> x >> y >> n) {
    if (l != d || u != r || n < 1)
      continue;
    Shape g{d, {}, r};
    for (char c : x + y)
      if (c != '-')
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
        v[p.pos].u = lin(y.u, x.u, dot(y.p, x.u),
                         p.j < g.l() ? -md(p.z * dot(x.p, y.u)) : 0);
        b.load(v, j);
      }
      b.eval(p.s, mult, res, offset, begin + l, len);
    }
  }
}
struct Stage {
  int r, total = 0, cnt = 0;
  map<Shape, int> offsets;
  map<Shape, vector<Waves>> tests;
  vector<Basis> bases;
  Matrix reduced{0, 0};
  Stage(int x) : r(x) {
    auto all = dims(7, r);
    for (auto const &[g, n] : all)
      if (g.h() == 8) {
        offsets[g] = total;
        total += n;
        bases.emplace_back(g);
        bases.back().build(n);
      }
    for (auto const &[g, n] : all)
      if (g.h() == 9) {
        auto &waves = tests[g];
        waves.resize(n + 8);
        cnt += n + 8;
        for (auto &w : waves)
          w = sample(g);
      }
  }
  void diag() {
    Matrix m(total, cnt);
    int at = 0;
    for (auto const &[g, waves] : tests) {
      auto p = plans(g);
      for (auto &b : bases)
        if (p.count(b))
          diff(b, g, p.at(b), m, offsets.at(b), at, waves.size(), waves);
      cerr << "diag " << r << " " << g << " " << timer() << endl;
      at += waves.size();
    }
    Row piv;
    {
      Matrix c = m;
      piv = c.rank();
    }
    cout << "h 8 d 7 r " << r << " probes " << total << " rank " << piv.size()
         << endl;
    vector<bool> keep(cnt);
    for (int i : piv)
      keep[i] = true;
    if (r == 4)
      for (int k = 0; k < 128; k++) {
        int i = 0;
        do {
          i = gen() % cnt;
        } while (keep[i]);
        keep[i] = true;
      }
    int n = count(keep.begin(), keep.end(), true);
    reduced = Matrix(total, n);
    for (int i = 0; i < total; i++) {
      int t = 0;
      for (int j = 0; j < cnt; j++)
        if (keep[j])
          reduced.a[i][t++] = m.a[i][j];
    }
    at = 0;
    for (auto &[g, waves] : tests) {
      vector<Waves> picked;
      for (auto &w : waves)
        if (keep[at++])
          picked.push_back(w);
      waves.swap(picked);
    }
    cnt = n;
  }
};
void cross(Stage &a, Stage &b, Matrix &res) {
  int at = a.cnt;
  for (auto const &[g, waves] : b.tests) {
    if (waves.empty())
      continue;
    for (int u = g.l(); u < g.h(); u++) {
      int sg = sign(u - g.l());
      Shape t = g;
      t.r--;
      Row perm;
      for (int i = 0; i < g.l(); i++)
        perm.push_back(i);
      perm.push_back(u);
      for (int i = g.l(); i < g.h(); i++)
        if (i != u)
          perm.push_back(i);
      for (int i = g.l(); i > 0 && g.x[perm[i]] < g.x[perm[i - 1]]; i--) {
        swap(perm[i], perm[i - 1]);
        sg = -sg;
      }
      for (int i = 0; i < t.h(); i++)
        t.x[i] = g.x[perm[i]];
      vector<Waves> w = waves;
      for (auto &v : w) {
        auto z = v;
        for (int i = 0; i < t.h(); i++)
          v[i] = z[perm[i]];
      }
      auto p = plans(t);
      for (auto &v : a.bases)
        if (p.count(v)) {
          auto plan = p.at(v);
          for (auto &term : plan)
            term.s = md(term.s * sg);
          // A vertical action is just the scalar factor q_j(v_i).
          // The omitted bracket part contributes to the other subset.
          diff(v, t, plan, res, a.offsets.at(v), at, w.size(), w);
        }
      cerr << "cross " << g << " " << u << " " << w.size() << " " << timer()
           << endl;
    }
    at += waves.size();
  }
}
void joint() {
  Stage a(3);
  a.diag();
  Stage b(4);
  b.diag();
  b.bases.clear();
  Matrix res(a.total + b.total, a.cnt + b.cnt);
  for (int i = 0; i < a.total; i++)
    copy(a.reduced.a[i].begin(), a.reduced.a[i].end(), res.a[i].begin());
  for (int i = 0; i < b.total; i++)
    copy(b.reduced.a[i].begin(), b.reduced.a[i].end(),
         res.a[a.total + i].begin() + a.cnt);
  a.reduced = Matrix(0, 0);
  b.reduced = Matrix(0, 0);
  cross(a, b, res);
  cout << "h 8 d 7 r 3+4 probes " << a.total + b.total << " rank "
       << res.rank().size() << endl;
  cerr << "time " << timer() << endl;
}

int solve(int h, int d, int r) {
  auto all = dims(d, r);
  map<Shape, int> offsets, tests;
  vector<Basis> b;
  int total = 0, height = 0;
  for (auto const &[g, n] : all)
    if (g.h() == h) {
      b.emplace_back(g);
      offsets[g] = total;
      b.back().build(n);
      total += n;
    }
  for (auto const &[g, n] : all)
    if (g.h() == h + 1) {
      tests[g] = n + 8;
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
  cout << "h " << h << " d " << d << " r " << r << " probes " << total
       << " rank " << rank << endl;
  return rank;
}

int main(int argc, char **argv) {
  assert(argc == 1 || argc == 3);
  if (argc == 1)
    joint();
  else
    solve(atoi(argv[1]), 7, atoi(argv[2]));
}
