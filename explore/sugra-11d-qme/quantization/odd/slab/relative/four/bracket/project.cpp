#include "scalar.hpp"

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
  assert(labels.size() == (vectors ? 4U : 5U));
  Row p(labels.size());
  iota(p.begin(), p.end(), 0);
  int out = 0;
  do {
    int term = parity(p);
    for (int i = 0; i < int(p.size()); i++) {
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
    if (b.flag == 3)
      for (int i = 0; i < (1 << b.h()); i++)
        if (__builtin_popcount(i) == 4)
          masks[b.vol[i]] = -i;
  }
  int value(const Waves &w) const {
    int prefactor = 1;
    for (int i = b.l(); i < b.h(); i++)
      prefactor = md(prefactor *
                     dot(w[i].u, w[i < b.h() - b.primary ? b.U() : b.K()].p));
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
    for (int first = 0; first < (1 << b.h()); first++) {
      if (__builtin_popcount(first) != b.primary)
        continue;
      for (int second = 0; second < (1 << b.h()); second++) {
        if ((first & second) || __builtin_popcount(second) != b.r)
          continue;
        Row order;
        for (int v : {0, 1, 2}) {
          Row p;
          for (int i = 0; i < b.h(); i++)
            if (((second >> i) & 1) + 2 * ((first >> i) & 1) == v)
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
        out += parity(order) * value(r);
      }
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

// For scalar-only momentum factors the marked arguments are fixed.
// Keep them in their original order, even if two partition rows agree.
int ordinary_bracket(const Scalar &scalar, const Shape &g, const Waves &w) {
  const auto &b = scalar.b;
  int out = 0;
  for (int i = 0; i < g.l(); i++)
    for (int j = i + 1; j < g.l(); j++) {
      Row excess{g.x[i] + g.x[j]};
      Waves v;
      for (int u = 0; u < g.h(); u++)
        if (u != i && u != j) {
          v[excess.size()] = w[u];
          excess.push_back(g.x[u]);
        }
      int pos = 0;
      while (pos + 1 < b.l() && excess[pos] > excess[pos + 1]) {
        swap(v[pos], v[pos + 1]);
        swap(excess[pos], excess[pos + 1]);
        pos++;
      }
      if (excess != b.x)
        continue;
      v[b.K()] = w[g.K()];
      v[b.U()] = w[g.U()];
      for (int z = 1; z < P; z++) {
        v[pos].p = lin(w[j].p, w[i].p, 1, z);
        v[pos].u =
            lin(w[i].u, w[j].u, -z * dot(w[i].p, w[j].u), dot(w[j].p, w[i].u));
        out += sign(i + j + pos) * powp(inv(z), g.x[i] + 1) * scalar.value(v);
      }
    }
  return md(out * inv(P - 1));
}

void scalar_comparison(int code, const string &part) {
  Input input(code, part);
  int tested = 0, nonzero = 0;
  for (auto &[g, n] : input.d)
    if (g.h() == 9) {
      for (auto &[q, actions] : plans(g)) {
        if (!input.d.count(q))
          continue;
        Basis b(q);
        for (int n = 0; n < 2000 && b.cols.empty(); n++)
          b.generate();
        if (b.cols.empty())
          continue;
        Scalar s(b);
        // Test the higher-weight conditions on every scalar covector.
        for (int it = 0; it < 5; it++) {
          auto w = sample(b);
          int v = s.value(w);
          for (int j = b.l(); j < b.h(); j++)
            for (int i = b.l(); i < j; i++) {
              auto u = w;
              u[j].p = lin(w[j].p, w[i].p, 1, 3);
              assert(s.value(u) == v);
            }
          for (int j = b.l(); j < b.h(); j++) {
            auto u = w;
            u[j].p = lin(w[j].p, w[j].p, 1, 2);
            assert(s.value(u) == md(v * powp(3, b.x[j] + 1)));
          }
        }
        vector<Waves> w{sample(g), sample(g)};
        Matrix result(1, w.size());
        diff(b, g, actions, result, 0, 0, w.size(), w);
        for (int i = 0; i < int(w.size()); i++) {
          int v = ordinary_bracket(s, g, w[i]);
          assert(v == result.a[0][i]);
          nonzero += v != 0;
        }
        tested++;
        if (tested >= 2 && nonzero)
          return;
      }
    }
  assert(tested && nonzero);
}

// Check all off-diagonal types on literal alternating contractions.
// The comparison sums over all possible active assignments after fusion.
void joint_comparison(int from, int to, int primary = 0) {
  assert(0 <= from && from < to && to <= 2);
  auto table = dims(primary);
  int tested = 0, nonzero = 0;
  for (auto &[g, n] : table) {
    if (g.h() != 9 || g.flag == 3 || g.r != to || (primary && g.x.back() < 5))
      continue;
    auto u = g;
    u.r = 0;
    auto actions = from == 1 ? secondaryPlans(g) : plans(u);
    for (auto &[src, p] : actions) {
      if (!table.count(src) || table.at(src) < 2)
        continue;
      assert(src.r == from);
      Basis b(src);
      for (int t = 0; t < 300 && b.cols.empty(); t++)
        b.generate();
      if (b.cols.empty())
        continue;
      Scalar direct(b);
      vector<Waves> w{sample(g), sample(g)};
      if (to == 2 && !primary) {
        ProbeSec rnd(to_string(32 + tested));
        w.push_back(rnd.next());
      }
      Matrix result(1, w.size());
      diff(b, g, p, result, 0, 0, w.size(), w);
      for (int i = 0; i < int(w.size()); i++) {
        int value = direct.bracket(g, w[i]);
        assert(result.a[0][i] == value);
        nonzero += value != 0;
        tested++;
      }
      if (tested >= 30 && nonzero >= 8)
        return;
    }
  }
  assert(tested >= 30 && nonzero >= 8);
}

int main() {
  scalar_comparison(11, "31");
  scalar_comparison(12, "321");
  scalar_comparison(20, "42");
  scalar_comparison(21, "333");
  scalar_comparison(22, "4211");
  scalar_comparison(22, "55");
  scalar_comparison(22, "551");
  gen.seed(128409311);
  for (int primary = 0; primary <= 2; primary++) {
    auto table = dims(primary);
    for (int s = 0; s <= 3; s++) {
      const int h = primary == 2 && s == 3 ? 9 : 8;
      int count = 0, nonzero = 0;
      for (auto &[g, v] : table)
        if (g.h() == h && (g.flag == 3 ? 3 : g.r) == s && v > 15) {
          auto actions = plans(g);
          for (auto &[src, p] : actions) {
            if (!table.count(src) || table.at(src) < 5)
              continue;
            Basis b(src);
            for (int t = 0; t < 300 && b.cols.empty(); t++)
              b.generate();
            if (b.cols.empty())
              continue;
            Scalar check(b);
            vector<Waves> w{sample(g), sample(g)};
            Matrix result(1, w.size());
            diff(b, g, p, result, 0, 0, w.size(), w);
            for (int i = 0; i < int(w.size()); i++) {
              int val = check.bracket(g, w[i]);
              assert(result.a[0][i] == val);
              nonzero += (val != 0);
            }
            if (s == 3) {
              auto u = g;
              u.r = 2;
              u.flag = -1;
              assert(check.bracket(u, sample(u)) == 0);
            }
            if (++count >= 4 && nonzero)
              break;
          }
          if (count >= 4 && nonzero)
            break;
        }
      assert(count >= 4 && nonzero);
    }
  }
  joint_comparison(0, 1);
  joint_comparison(0, 2);
  joint_comparison(1, 2);
  joint_comparison(1, 2, 1);
}
