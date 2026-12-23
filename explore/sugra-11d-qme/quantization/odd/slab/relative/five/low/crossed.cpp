#include "stage.hpp"

int parity(const Row &order) {
  int s = 1;
  for (size_t i = 0; i < order.size(); i++)
    for (size_t j = 0; j < i; j++)
      if (order[j] > order[i])
        s = -s;
  return s;
}
int determinant(const Waves &w, int mask, bool vectors) {
  Row labels;
  for (int i = 0; mask; i++, mask >>= 1)
    if (mask & 1)
      labels.push_back(i);
  assert(labels.size() == 5);
  Row p{0, 1, 2, 3, 4};
  int out = 0;
  do {
    int term = parity(p);
    for (int i = 0; i < 5; i++) {
      const Wave &a = w[labels[i]];
      term *= vectors ? a.u[p[i]] : a.p[p[i]];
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
    int prefactor = 1;
    for (int i = b.l(); i < b.h(); i++)
      prefactor = md(prefactor * dot(w[i].u, w[b.k()].p));
    if (!prefactor)
      return 0;
    vector<int> tab(masks.size(), -1);
    int out = 0;
    for (const auto &t : b.cols.front()) {
      int v = 1;
      for (auto j : t.id) {
        const auto &bun = b.bundles[j];
        v = md(v * powp(3, bun.scale));
        for (int at = 0; at < bun.len; at++) {
          int s = bun.pos[at];
          if (tab[s] < 0) {
            int mask = masks[s];
            tab[s] = mask ? determinant(w, abs(mask), mask < 0)
                          : dot(w[s / b.m()].u, w[s % b.m()].p);
          }
          v = md(v * tab[s]);
        }
      }
      out += v;
    }
    return md(prefactor * out);
  }
  int projected(const Row &excess, const Waves &w) const {
    int out = 0;
    for (int mask = 0; mask < (1 << b.h()); mask++) {
      if (__builtin_popcount(mask) != b.r)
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
      for (int i = 0; i < 3; i++)
        r[b.k() + i] = w[b.k() + i];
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
        for (int i = 0; i < 3; i++)
          f[b.k() + i] = w[g.k() + i];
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
  Stream two(8, 2);
  auto one_shapes = dims(5, 1, false);
  Stream one(8, 1);
  two.one = &one;
  Matrix identity(1, 1);
  identity.a[0][0] = 1;
  one.K.append(0, std::move(identity));
  int calls = 0, hits = 0, nonzero = 0;
  for (auto &[target, n] : two.all)
    if (target.h() == 9) {
      auto p = crossed(target);
      int tried = 0;
      for (auto &[v, actions] : p) {
        if (!one_shapes.count(v) || one_shapes.at(v) < 20)
          continue;
        Shape b = v;
        if (b.x.back() <= 2)
          b.flag = tried % 2;
        one.bases.clear();
        one.start.clear();
        two.cache.clear();
        one.start[b] = 0;
        one.bases.emplace_back(b);
        auto &basis = one.bases.front();
        for (int i = 0; i < 400 && basis.cols.empty(); i++)
          basis.generate();
        if (basis.cols.empty())
          continue;
        Scalar literal(basis);
        for (int d : {-1, 0, 6}) {
          vector<Waves> w{sample(target), sample(target)};
          if (d >= 0)
            for (auto &v : w)
              singleton(v, target, d);
          auto side = two.cross(target, p, w, d);
          for (int j = 0; j < int(w.size()); j++) {
            auto &v = w[j];
            int value =
                target.flag == 1
                    ? md(inv(2) *
                         (literal.bracket(target, shifted(target, v, 1)) -
                          literal.bracket(target, shifted(target, v, -1))))
                    : literal.bracket(target, shifted(target, v, 1));
            assert(side.a[0][j] == value);
            calls++;
            hits += (value != 0);
            if (d >= 0)
              nonzero += (value != 0);
          }
        }
        if (++tried == 2)
          break;
      }
      assert(tried >= 1);
    }
  assert(hits && nonzero);
  cout << "direct " << calls << " nonzero " << hits << " singleton nonzero "
       << nonzero << endl;
}
