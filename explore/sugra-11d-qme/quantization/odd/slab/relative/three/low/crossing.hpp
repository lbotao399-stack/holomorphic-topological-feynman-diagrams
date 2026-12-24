#pragma once
#include <memory>
using FullPlan = map<pair<Shape, int>, vector<Action>>;
FullPlan crossed(const Shape &g, int marked, int q) {
  assert(0 <= marked && marked <= 3 && g.p + g.q >= marked && q <= 1);
  FullPlan out;
  int h = g.h();
  for (int i = 0; i < h - g.r; i++)
    for (int j = i + 1; j < h; j++)
      for (int mask = 0; mask < (1 << (g.p + g.q)); mask++) {
        if (__builtin_popcount(mask) != marked)
          continue;
        int chosen = mask << g.n();
        if (chosen >> i & 1)
          continue;
        if (q && !(chosen >> (g.n() + g.p) & 1))
          continue;
        Row order{j};
        for (int t = 0; t < h; t++)
          if (t != i && t != j)
            order.push_back(t);
        auto key = [&](int u) {
          return pair((u >= h - g.r) * 2 + ((chosen >> u) & 1),
                      g.x[u] + (u == j ? g.x[i] : 0));
        };
        int sg = sign(i + j);
        for (int a = 1; a < h - 1; a++)
          for (int b = a; b && key(order[b]) < key(order[b - 1]); b--) {
            swap(order[b], order[b - 1]);
            sg = -sg;
          }
        Shape src{g.r, marked - q, q, {}};
        int hidden = 0;
        for (int k : order) {
          if (k >= g.n() && k < h - g.r && !(chosen >> k & 1))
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
Vec polarization(const Shape &g, int i, const Vec &q, bool primary = false) {
  if (!g.group(i))
    return horizontal(q);
  Vec v{};
  int axis = primary ? 4 : g.group(i) + 1;
  v[axis] = 1;
  int index = q[0] ? 0 : 1;
  v[index] = md(-q[axis] * inv(q[index]));
  return v;
}
void crossdiff(Basis &b, int hidden, const Shape &g,
               const vector<Action> &actions, Matrix &res,
               const vector<Waves> &waves, bool primary = false) {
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
        Vec x = polarization(g, p.i, w[p.i], primary);
        int lead = pair5(x, w[p.j]);
        auto current = [&](int t) {
          int id = p.order[t];
          Vec y = polarization(g, id, w[id], primary);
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
          for (int i = 0; i < b.h(); i++) {
            b.tab[(1 << b.h()) | (t << 3) | i].v[j] = logs.L[pair5(a, q[i])];
            if (b.p == 2)
              b.tab[(2 << b.h()) | (t << 3) | i].v[j] =
                  logs.L[md(a[0] * q[i][0] + a[1] * q[i][1])];
          }
        }
        if (g.q && !b.q && b.p >= 2) {
          b.tab[0].v[j] = 0;
          Vec other{};
          if (hidden) {
            assert(b.p == 2 && __builtin_popcount(hidden) == 1);
            other = current(__builtin_ctz(hidden));
          }
          for (int role = 0; role < b.p; role++) {
            Vec a = current(b.n() + role);
            for (auto &m : b.minors)
              if (m.order == 3) {
                auto det3 = [&](int r, int s, int t) {
                  int sum = 0;
                  for (int l = 0; l < 3; l++) {
                    auto &x = q[m.slot[l]], &y = q[m.slot[(l + 1) % 3]],
                         &z = q[m.slot[(l + 2) % 3]];
                    sum += x[t] * (y[r] * z[s] - y[s] * z[r]);
                  }
                  return md(sum);
                };
                int d = md(a[2] * det3(0, 1, 2) + a[3] * det3(0, 1, 3));
                b.tab[((3 + role) << b.h()) | m.msk].v[j] = logs.L[d];
                if (hidden) {
                  int d134 = det3(0, 2, 3), d234 = det3(1, 2, 3);
                  int extra = md((a[2] * other[3] - a[3] * other[2]) * inv(2));
                  for (int t = 0; t < b.n(); t++) {
                    int c = md((other[0] * q[t][0] + other[1] * q[t][1]) * d +
                               extra * (d234 * q[t][0] - d134 * q[t][1]));
                    b.tab[(6 << b.h()) + ((8 * role + t) << 6) + triple(m.msk)]
                        .v[j] = logs.L[c];
                  }
                }
              }
          }
        } else if (b.q) {
          Vec a = current(b.n()), c = current(b.n() + 1);
          mult[j] = md(mult[j] * (a[2] * c[3] - a[3] * c[2]));
        } else if (b.p == 2) {
          for (int i = b.n(); i < b.n() + b.p; i++)
            mult[j] = md(mult[j] * current(i)[2]);
        } else if (b.p) {
          Vec a = current(b.n());
          int axis = primary ? 4 : 3;
          if (!a[axis])
            mult[j] = md(mult[j] * a[2]);
          else
            for (auto &m : b.minors)
              if (m.order == 3) {
                int s = 0;
                for (int i = 0; i < 3; i++) {
                  int r = m.slot[i];
                  s += (a[2] * q[r][2] + a[axis] * q[r][axis]) *
                       det(q[m.slot[(i + 1) % 3]], q[m.slot[(i + 2) % 3]]);
                }
                b.tab[m.msk].v[j] = logs.L[md(s)];
              }
        }
      }
      b.eval(p.s, mult, res, 0, l, len);
    }
  }
}
struct Cross {
  bool alternating = false;
  // A column at 000 or 010 has no prescribed k position. At the 100
  // probe the last slot is an ordinary transverse mark along axis five.
  bool primary = false;
  Shape acting(const Shape &target) const {
    if (!primary)
      return target;
    assert(target.r == 1 && !target.p && !target.q);
    return Shape{0, 1, 0, target.x};
  }
  struct Job {
    unique_ptr<Basis> b;
    int hidden, offset;
    vector<Action> actions;
  };
  vector<Job> jobs;
  void enter(const Shape &target, const vector<Basis> &old,
             const map<Shape, int> &start) {
    primary = !old.empty() && old.front().r != target.r;
    if (primary)
      assert(!old.front().r && old.front().p <= 1 && !old.front().q);
    auto g = acting(target);
    assert(g.r <= 1 && g.p + g.q <= 3 && g.h() >= 7 && g.h() <= 9);
    if (old.empty())
      return;
    for (auto &[key, terms] :
         crossed(g, old.front().p + old.front().q, old.front().q)) {
      auto &[s, hide] = key;
      for (const auto &orig : old)
        if (possible(orig, s)) {
          auto t = make_unique<Basis>(static_cast<const Shape &>(orig));
          bool mixed = g.q && !s.q && s.p >= 2;
          t->tab.resize(mixed ? 4096 : 3 << s.h());
          if (!(orig == s)) {
            t->actions.clear();
            bool any = false;
            for (auto &f : t->forms) {
              auto &a = t->actions.emplace_back(f.perms(orig, s));
              any |= !a.empty();
            }
            if (!any)
              continue;
          }
          for (auto &d : orig.desc)
            t->cols.push_back(
                t->expand(d, t->actions[d.pat], nullptr, hide, mixed));
          t->actions.clear();
          t->ids.clear();
          jobs.push_back({std::move(t), hide, start.at(orig), terms});
        }
    }
  }
  Matrix evaluate(const Shape &target, const vector<Waves> &w, const Matrix &K,
                  int first = 0) {
    auto g = acting(target);
    Matrix out(K.rows(), w.size());
    for (auto &j : jobs) {
      Matrix v(j.b->cols.size(), w.size());
      crossdiff(*j.b, j.hidden, g, j.actions, v, w, primary);
      if (alternating && g.p == 1 && g.q == 1) {
        vector<Waves> swapped = w;
        for (auto &x : swapped)
          for (int slot = 0; slot < g.h(); slot++)
            swap(x[slot][2], x[slot][3]);
        crossdiff(*j.b, j.hidden, g, j.actions, v, swapped);
        for (auto &row : v.a)
          for (auto &value : row)
            value = md(value * inv(2));
      }
      add_product(out, K, j.offset - first, v, 0);
    }
    return out;
  }
};
