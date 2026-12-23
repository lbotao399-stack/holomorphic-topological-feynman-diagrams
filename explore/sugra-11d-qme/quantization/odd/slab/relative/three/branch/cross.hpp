#pragma once
Vec horizontal(const Vec &q) { return {md(-q[1]), q[0], 0, 0, 0}; }
int pair5(const Vec &x, const Vec &y) {
  return md(inner_product(x.begin(), x.end(), y.begin(), 0));
}
Vec marked(const Vec &q) {
  Vec v{0, 0, 1, 0, 0};
  int index = q[0] ? 0 : 1;
  v[index] = md(-q[2] * inv(q[index]));
  return v;
}
void crossdiff(Basis &b, int active, const vector<Action> &actions, Matrix &res,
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
        int U = b.h() - b.r;
        Vec v = marked(w[U]);
        int d = det(w[p.i], w[p.j]);
        if (p.i == U) {
          assert(active < 0 && p.j > U);
          mult[j] = pair5(w[p.j], v);
        } else if (p.j == U) {
          assert(active == p.pos);
          Vec x = horizontal(w[p.i]);
          int e = -p.z * pair5(v, w[p.i]);
          for (int a = 0; a < 5; a++)
            v[a] = md(d * v[a] + e * x[a]);
          mult[j] = 1;
        } else
          mult[j] = d;
        if (active >= 0)
          assert(!pair5(v, q[active]));
        b.load(q, j);
        for (int i = 0; i < b.h(); i++)
          b.tab[(1 << b.h()) | ((active < 0 ? 0 : active) << 3) | i].v[j] =
              logs.L[pair5(v, q[i])];
      }
      b.eval(p.s, mult, res, 0, l, len);
    }
  }
}
struct Cross {
  struct Job {
    unique_ptr<Basis> b;
    int active, offset;
    vector<Action> actions;
  };
  vector<Job> jobs;
  void enter(const Shape &g, const vector<Basis> &old,
             const map<Shape, int> &start) {
    assert(g.r <= 2 && g.p == 1 && g.q == 0 && g.h() == 9);
    Shape target = g;
    target.p = 0;
    auto acts = plans(target);
    for (auto &b : old)
      if (acts.count(b)) {
        map<int, vector<Action>> assignments;
        for (auto &p : acts.at(b)) {
          int U = b.h() - b.r;
          int active =
              find(p.order.begin(), p.order.end(), U) - p.order.begin();
          if (active == b.h())
            active = -1;
          assignments[active].push_back(p);
        }
        for (auto &[i, terms] : assignments) {
          auto t = make_unique<Basis>(static_cast<const Shape &>(b));
          t->tab.resize((1 << b.h()) + 64);
          for (auto &d : b.desc)
            t->cols.push_back(
                t->expand(d, t->actions[d.pat], nullptr, (i < 0 ? 0 : 1 << i)));
          t->actions.clear();
          t->ids.clear();
          jobs.push_back({std::move(t), i, start.at(b), terms});
        }
      }
  }
  Matrix evaluate(const Shape &g, const vector<Waves> &w, const Matrix &K,
                  int first = 0) {
    assert(g.h() == 9);
    Matrix out(K.rows(), w.size());
    for (auto &j : jobs) {
      Matrix v(j.b->cols.size(), w.size());
      crossdiff(*j.b, j.active, j.actions, v, w);
      add_product(out, K, j.offset - first, v, 0);
    }
    return out;
  }
};
