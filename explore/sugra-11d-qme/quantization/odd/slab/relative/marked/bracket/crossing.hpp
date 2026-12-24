#pragma once
#include <memory>
using FullPlan = map<pair<Shape, int>, vector<Action>>;
FullPlan crossed(const Shape &g, int p, int q) {
  assert(g.r == 0 && p + q <= 3 && q <= p && p + q <= g.p + g.q && g.q <= 1);
  FullPlan out;
  int h = g.h();
  for (int i = 0; i < h; i++)
    for (int j = i + 1; j < h; j++)
      for (int mask = 0; mask < (1 << (g.p + g.q)); mask++) {
        if (__builtin_popcount(mask) != p + q)
          continue;
        int chosen = mask << g.n();
        if (chosen >> i & 1)
          continue;
        int last = q ? 31 - __builtin_clz(chosen) : -1;
        Row order{j};
        for (int k = 0; k < h; k++)
          if (k != i && k != j)
            order.push_back(k);
        auto key = [&](int t) {
          return pair(((chosen >> t) & 1) + (t == last),
                      g.x[t] + (t == j ? g.x[i] : 0));
        };
        int sg = sign(i + j);
        for (int a = 1; a < h - 1; a++)
          for (int b = a; b && key(order[b]) < key(order[b - 1]); b--) {
            swap(order[b], order[b - 1]);
            sg = -sg;
          }
        Shape src{0, p, q, {}};
        int hidden = 0;
        for (int k : order) {
          if (k >= g.n() && !(chosen >> k & 1))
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
        Waves v{};
        for (int k = 0; k < b.h(); k++)
          v[k] = g.group(p.order[k]) ? current(k) : horizontal(q[k]);
        b.extras(q, v, j);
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
    assert(g.r <= 1 && g.p + g.q <= 3 && g.h() >= 7 && g.h() <= 10);
    if (old.empty() || old.front().q > g.q)
      return;
    for (auto &[key, terms] : crossed(g, old.front().p, old.front().q)) {
      auto &[s, hide] = key;
      for (auto &b : old) {
        if (!possible(b, s))
          continue;
        auto t = make_unique<Basis>(static_cast<const Shape &>(b));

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
