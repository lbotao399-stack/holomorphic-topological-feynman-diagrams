#pragma once
#include <memory>
using FullPlan = map<pair<Shape, int>, vector<Action>>;
FullPlan crossed(const Shape &g, int marked) {
  assert(0 <= marked && marked <= 1 && g.r == 0 && g.q == 0 && g.p > marked &&
         g.p <= 2);
  FullPlan out;
  int h = g.h();
  for (int i = 0; i < h - g.r; i++)
    for (int j = i + 1; j < h; j++) {
      for (int pick = marked ? g.n() : -1; pick < (marked ? h - g.r : 0);
           pick++) {
        if (i == pick)
          continue;
        Row order{j};
        for (int t = 0; t < h; t++)
          if (t != i && t != j)
            order.push_back(t);
        auto key = [&](int u) {
          return pair((u >= h - g.r) * 2 + (u == pick),
                      g.x[u] + (u == j ? g.x[i] : 0));
        };
        int sg = sign(i + j);
        for (int a = 1; a < h - 1; a++)
          for (int b = a; b && key(order[b]) < key(order[b - 1]); b--) {
            swap(order[b], order[b - 1]);
            sg = -sg;
          }
        Shape src{g.r, marked, 0, {}};
        int hidden = 0;
        for (int k : order) {
          if (k >= g.n() && k < h - g.r && k != pick)
            hidden |= 1 << src.h();
          src.x.push_back(key(k).second);
        }
        int pos = find(order.begin(), order.end(), j) - order.begin();
        int count = 1;
        while (count <= 1 + max(g.x[i], g.x[j]))
          count *= 2;
        assert(count <= 16);
        auto &seq = out[{src, hidden}];
        for (int t = 0; t < count; t++) {
          int z = powp(3, t * 16 / count);
          seq.push_back({i, j, md(sg * inv(count) * powp(inv(z), g.x[i] + 1)),
                         z, pos, order});
        }
      }
    }
  return out;
}
Vec horizontal(const Vec &q) { return {md(-q[1]), q[0], 0, 0, 0}; }
int pair5(const Vec &x, const Vec &y) {
  return md(inner_product(x.begin(), x.end(), y.begin(), 0));
}
Vec polarization(const Shape &g, int i, const Vec &q) {
  if (!g.group(i))
    return horizontal(q);
  Vec v{};
  v[g.group(i) + 1] = 1;
  int index = q[0] ? 0 : 1;
  v[index] = md(-q[g.group(i) + 1] * inv(q[index]));
  return v;
}
void crossdiff(Basis &b, int hidden, const Shape &g,
               const vector<Action> &actions, Matrix &res,
               const vector<Waves> &waves) {
  int count = waves.size();
  for (int l = 0; l < count; l += W) {
    int len = min(W, count - l), mult[W];
    for (auto &p : actions) {
      for (int j = 0; j < len; j++) {
        const auto &w = waves[l + j];
        Waves q;
        for (int i = 0; i < b.h(); i++)
          q[i] = w[p.order[i]];
        q[p.pos] = fused(w[p.i], w[p.j], p.z);
        Vec x = polarization(g, p.i, w[p.i]);
        int lead = pair5(x, w[p.j]);
        auto current = [&](int t) {
          int id = p.order[t];
          Vec y = polarization(g, id, w[id]);
          if (t == p.pos) {
            int trail = md(-p.z * pair5(y, w[p.i]));
            for (int k = 0; k < 5; k++)
              y[k] = md(lead * y[k] + trail * x[k]);
          }
          assert(!pair5(y, q[t]));
          return y;
        };
        mult[j] = (!g.group(p.j) || g.group(p.j) == 3) ? lead : 1;
        b.load(q, j);
        for (int mask = hidden; mask; mask &= mask - 1) {
          int t = __builtin_ctz(mask);
          Vec a = current(t);
          for (int i = 0; i < b.h(); i++)
            b.tab[(1 << b.h()) + 64 + 8 * t + i].v[j] =
                logs.L[md(a[0] * q[i][0] + a[1] * q[i][1])];
          for (int i = 0; i < b.h(); i++)
            b.tab[(1 << b.h()) | (t << 3) | i].v[j] = logs.L[pair5(a, q[i])];
        }
        if (b.p)
          mult[j] = md(mult[j] * current(b.n())[2]);
      }
      b.eval(p.s, mult, res, 0, l, len);
    }
  }
}
struct Cross {
  struct Job {
    unique_ptr<Basis> b;
    int hidden, offset;
    vector<Action> actions;
  };
  vector<Job> jobs;
  void enter(const Shape &g, const vector<Basis> &old,
             const map<Shape, int> &start) {
    assert(g.r <= 1 && g.p + g.q <= 3 && g.h() >= 7 && g.h() <= 9);
    if (old.empty())
      return;
    for (auto &[key, terms] : crossed(g, old.front().p + old.front().q)) {
      auto &[s, hide] = key;
      for (auto &b : old) {
        if (!possible(b, s))
          continue;
        auto t = make_unique<Basis>(static_cast<const Shape &>(b));
        t->tab.resize((1 << b.h()) + 128);
        if (b != s) {
          t->actions.clear();
          for (auto &f : t->forms)
            t->actions.push_back(f.perms(b, s));
        }
        bool any = false;
        for (auto &d : b.desc) {
          t->cols.push_back(t->expand(d, t->actions[d.pat], nullptr, hide));
          any |= !t->cols.back().empty();
        }
        if (!any)
          continue;
        t->actions.clear();
        t->ids.clear();
        jobs.push_back({std::move(t), hide, start.at(b), terms});
      }
    }
  }
  Matrix evaluate(const Shape &g, const vector<Waves> &w, const Matrix &K,
                  int first = 0) {
    Matrix out(K.rows(), w.size());
    for (auto &j : jobs) {
      Matrix v(j.b->cols.size(), w.size());
      crossdiff(*j.b, j.hidden, g, j.actions, v, w);
      add_product(out, K, j.offset - first, v, 0);
    }
    return out;
  }
};
