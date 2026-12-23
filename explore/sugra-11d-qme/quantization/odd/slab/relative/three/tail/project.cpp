#include "stage.hpp"

int parity(const Row &order) {
  int s = 1;
  for (size_t i = 0; i < order.size(); i++)
    for (size_t j = 0; j < i; j++)
      if (order[j] > order[i])
        s = -s;
  return s;
}
int determinant(const Waves &w, int mask) {
  Row labels;
  for (int i = 0; mask; i++, mask >>= 1)
    if (mask & 1)
      labels.push_back(i);
  assert(labels.size() == 5U);
  Row p(labels.size());
  iota(p.begin(), p.end(), 0);
  int out = 0;
  do {
    int term = parity(p);
    for (int i = 0; i < int(p.size()); i++) {
      const Wave &a = w[labels[i]];
      term *= a.p[p[i]];
    }
    out += term;
  } while (next_permutation(p.begin(), p.end()));
  return md(out);
}
struct Scalar {
  const Basis &b;
  vector<int> masks;
  Scalar(const Basis &b) : b(b), masks(b.tab.size()) {
    for (int i = 0; i < (1 << b.m()); i++)
      if (__builtin_popcount(i) == 5)
        masks[b.positions[i]] = i;
  }
  int value(const Waves &w) const {
    int n = b.r + b.primary;
    Row g(n), y(n), z(n);
    for (int i = 0; i < n; i++) {
      g[i] = dot(w[b.l() + i].u, w[b.K()].p);
      y[i] = dot(w[b.l() + i].u, w[b.U()].p);
      z[i] = dot(w[b.l() + i].u, w[b.V()].p);
      if (!g[i] && !y[i] && !z[i])
        return 0;
    }
    auto cross = [&](int i, int j) { return md(y[i] * z[j] - z[i] * y[j]); };
    vector<int> tab(masks.size(), -1);
    int out = 0;
    for (const auto &t : b.cols.front()) {
      int v = 1, marked = -1;
      for (auto j : t.id) {
        const auto &bun = b.bundles[j];
        v = md(v * powp(3, bun.scale));
        for (int at = 0; at < bun.len; at++) {
          int s = bun.pos[at];
          if (s >= b.head) {
            assert(marked < 0);
            marked = s - b.head;
            continue;
          }
          int mask = masks[s];
          if (tab[s] < 0)
            tab[s] = mask ? determinant(w, mask)
                          : dot(w[s / b.m()].u, w[s % b.m()].p);
          v = md(v * tab[s]);
        }
      }
      assert(marked >= 0);
      const auto &c = b.choices.at(marked);
      int triple = 0;
      for (int j = 0; j < 3; j++)
        triple += g[c[j]] * cross(c[(j + 1) % 3], c[(j + 2) % 3]);
      v = md(v * triple);
      for (int i = 0; i < n; i++)
        if (find(c.begin(), c.end(), i) == c.end())
          v = md(v * g[i]);
      out += v;
    }
    return md(out);
  }
  int projected(const Row &excess, const Waves &w) const {
    int out = 0;
    for (int mask = 0; mask < (1 << b.h()); mask++) {
      if (__builtin_popcount(mask) != b.primary + b.r)
        continue;
      Row order;
      for (int v : {0, 1}) {
        Row p;
        for (int i = 0; i < b.h(); i++)
          if (((mask >> i) & 1) == v)
            p.push_back(i);
        stable_sort(p.begin(), p.end(),
                    [&](int i, int j) { return excess[i] < excess[j]; });
        order.insert(order.end(), p.begin(), p.end());
      }
      bool ok = true;
      for (int i = 0; i < b.h(); i++)
        if (excess[order[i]] != b.x[i])
          ok = false;
      if (!ok)
        continue;
      Waves r;
      for (int i = 0; i < b.h(); i++)
        r[i] = w[order[i]];
      r[b.K()] = w[b.K()];
      r[b.U()] = w[b.U()];
      r[b.V()] = w[b.V()];
      out += parity(order) * value(r);
    }
    return md(out);
  }
  int bracket(const Shape &g, const Waves &w) const {
    int out = 0;
    for (int i = 0; i < g.h(); i++)
      for (int j = i + 1; j < g.h(); j++) {
        Row a{g.x[i] + g.x[j]};
        Waves f;
        for (int t = 0; t < g.h(); t++)
          if (t != i && t != j) {
            f[a.size()] = w[t];
            a.push_back(g.x[t]);
          }
        f[b.K()] = w[g.K()];
        f[b.U()] = w[g.U()];
        f[b.V()] = w[g.V()];
        int sum = 0;
        for (int z = 1; z < P; z++) {
          f[0].p = lin(w[j].p, w[i].p, 1, z);
          f[0].u = lin(w[i].u, w[j].u, -z * dot(w[i].p, w[j].u),
                       dot(w[j].p, w[i].u));
          assert(!dot(f[0].p, f[0].u));
          sum += powp(inv(z), g.x[i] + 1) * projected(a, f);
        }
        out += sign(i + j) * md(sum);
      }
    return md(out * inv(P - 1));
  }
};

int main() {
  for (int k : {32})
    for (int h : {8, 9}) {
      auto table = dims(k);
      int count = 0, nonzero = 0, raw = 0;
      for (auto &[g, v] : table)
        if (g.h() == h && v > 4) {
          auto actions = plans(g);
          for (auto &[src, p] : actions) {
            if (!table.count(src) || table.at(src) < 2)
              continue;
            Basis b(src);
            for (int t = 0; t < 300 && b.cols.empty(); t++)
              b.generate();
            if (b.cols.empty())
              continue;
            Scalar check(b);
            vector<Waves> w{sample(g), sample(g), sample(g)};
            Matrix result(1, w.size());
            diff(b, g, p, result, 0, 0, w.size(), w);
            for (int i = 0; i < int(w.size()); i++) {
              int val = check.bracket(g, w[i]);
              assert(result.a[0][i] == val);
              nonzero += (val != 0);
              auto z = sample(src);
              for (int j = 0; j < src.h(); j++) {
                auto &q = z[j];
                q.u[2] = gen() % P;
                q.u[3] = gen() % P;
                q.u[4] = gen() % P;
                int a = 0;
                while (!q.p[a])
                  a++;
                q.u[a] = md(q.u[a] - dot(q.p, q.u) * inv(q.p[a]));
                assert(!dot(q.p, q.u));
              }
              int literal = check.value(z);
              raw += (literal != 0);
              z[src.U()].p = lin(z[src.U()].p, z[src.K()].p, 1, 7);
              assert(literal == check.value(z));
              z[src.V()].p = lin(z[src.V()].p, z[src.K()].p, 1, 3);
              assert(literal == check.value(z));
              auto earlier = g;
              Waves low = sample(earlier);
              for (int j = 0; j < earlier.h(); j++)
                if (low[j].u[4]) {
                  low[j].u[4] = 0;
                  low[j].u[3] = 1;
                  int a = 0;
                  while (!low[j].p[a])
                    a++;
                  low[j].u[a] = md(low[j].u[a] -
                                   dot(low[j].p, low[j].u) * inv(low[j].p[a]));
                  break;
                }
              assert(!check.bracket(earlier, low));
            }
            if (++count >= 4 && nonzero && raw)
              break;
          }
          if (count >= 4 && nonzero && raw)
            break;
        }
      cerr << k << " " << h << " " << count << " " << nonzero << " " << raw
           << endl;
      assert(count >= 4 && nonzero && raw);
    }
}
