#include "../branch/maps.hpp"
#include "crossing.hpp"
#include <memory>
Vec unit(int i) {
  Vec a{};
  a[i] = 1;
  return a;
}
Waves vectors(const Shape &g, const Waves &w) {
  Waves out{};
  for (int i = 0; i < g.h(); i++) {
    if (!g.group(i))
      out[i] = {md(-w[i][1]), w[i][0], 0, 0, 0};
    else {
      out[i] = unit(g.group(i) + 1);
      int j = w[i][0] ? 0 : 1;
      out[i][j] = md(-pair5(out[i], w[i]) * inv(w[i][j]));
    }
    assert(!pair5(out[i], w[i]));
  }
  return out;
}
int scalar(const Waves &w, const Row &perm, int mask, vector<Vec> x = {}) {
  int n = __builtin_popcount(mask);
  if (x.empty())
    for (int j = 0; j < n; j++)
      x.push_back(unit(j));
  assert(n == int(x.size()));
  Row slots;
  for (int m = mask; m; m &= m - 1)
    slots.push_back(perm[__builtin_ctz(m)]);
  int A[5][5];
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      A[i][j] = pair5(w[slots[i]], x[j]);
  Row p(n);
  iota(p.begin(), p.end(), 0);
  int sum = 0;
  do {
    int v = parity(p);
    for (int j = 0; j < n; j++)
      v *= A[j][p[j]];
    sum += v;
  } while (next_permutation(p.begin(), p.end()));
  return md(sum);
}
int literal(const Basis &b, const Descriptor &d, const Row &orders,
            const Waves &w, const Waves &x) {
  int total = 0;
  auto &form = b.forms[d.pat];
  Row perm(b.h());
  auto walk = [&](auto &&self, int i, int used) -> void {
    if (i < b.h()) {
      for (int j = 0; j < b.h(); j++)
        if (!(used >> j & 1) && orders[j] == b.x[i]) {
          if (b.r && (b.group(i) == 3) != bool(x[j][4]))
            continue;
          perm[i] = j;
          self(self, i + 1, used | (1 << j));
        }
      return;
    }
    int pref = parity(perm);
    for (int i = b.h() - b.r; i < b.h(); i++)
      pref = md(pref * x[perm[i]][4]);
    for (int i : form.free)
      pref = md(pref * pair5(w[perm[d.pairs[i]]], x[perm[i]]));
    if (!pref)
      return;
    for (int i = 0; i < 3; i++) {
      pref = md(pref * scalar(w, perm, d.masks[i]));
      if (!pref)
        return;
    }
    if (!b.p) {
      total = md(total + pref * scalar(w, perm, d.masks[3]));
      return;
    }
    auto aux = [&](int swap) {
      int prod = 1, k = 0, U = 3 + b.q, V = 3;
      for (auto &g : form.groups) {
        bool hasV = b.group(g.back()) == 2;
        int count = 3 + hasV - int(g.size());
        vector<Vec> values;
        for (int i = 0; i < count; i++)
          values.push_back(unit((k++) ^ swap));
        for (int j : g)
          values.push_back(x[perm[j]]);
        int mask = d.masks[hasV ? V++ : U++];
        prod = md(prod * scalar(w, perm, mask, values));
        if (!prod)
          return 0;
      }
      assert(k == 2);
      return prod;
    };
    total = md(total + pref * md(aux(0) - aux(1)) * inv(2));
    // A split pair of auxiliary vectors uses the full antisymmetrization.
    bool split = false;
    for (auto &g : form.groups)
      if (3 + (b.group(g.back()) == 2) - int(g.size()) == 1)
        split = true;
    if (split)
      total = md(total + pref * md(aux(0) - aux(1)) * inv(2));
  };
  walk(walk, 0, 0);
  return total;
}
int direct(const Basis &b, const Shape &g, const Waves &w, bool other = false) {
  Waves x = vectors(g, w);
  if (other) {
    for (int i = g.n(); i < g.n() + 2; i++) {
      x[i] = unit(i == g.n() ? 3 : 2);
      int j = w[i][0] ? 0 : 1;
      x[i][j] = md(-pair5(x[i], w[i]) * inv(w[i][j]));
      assert(!pair5(x[i], w[i]));
    }
  }
  int sum = 0;
  for (int i = 0; i < g.h(); i++)
    for (int j = i + 1; j < g.h(); j++) {
      Row orders{g.x[i] + g.x[j]};
      Waves mom{}, vec{};
      for (int k = 0; k < g.h(); k++)
        if (k != i && k != j) {
          mom[orders.size()] = w[k];
          vec[orders.size()] = x[k];
          orders.push_back(g.x[k]);
        }
      if (!is_permutation(orders.begin(), orders.end(), b.x.begin()))
        continue;
      for (int z = 1; z < P; z++) {
        mom[0] = fused(w[i], w[j], z);
        for (int a = 0; a < 5; a++)
          vec[0][a] =
              md(pair5(w[j], x[i]) * x[j][a] - z * pair5(w[i], x[j]) * x[i][a]);
        assert(!pair5(mom[0], vec[0]));
        int value = literal(b, b.desc[0], orders, mom, vec);
        sum = md(sum + sign(i + j) * powp(inv(z), g.x[i] + 1) * value);
      }
    }
  return md(sum * inv(P - 1));
}

void verify(bool both, bool alternating = false, bool third = false) {
  int checks = 0, hits = 0;
  for (int r : {0, 1})
    for (int sec :
         third ? (both ? Row{20} : Row{10}) : (both ? Row{11} : Row{0, 10}))
      for (int tar : third ? Row{30} : (both ? Row{21} : Row{10, 11, 20}))
        for (int h : {7, 8})
          if (sec < tar) {
            auto src = dims(100 * r + sec), tgt = dims(100 * r + tar);
            int local = 0;
            for (auto &[g, n] : tgt)
              if (g.h() == h + 1) {
                set<Shape> a;
                for (auto &[k, seq] : crossed(g, sec / 10 + sec % 10, sec % 10))
                  a.insert(k.first);
                vector<Basis> basis;
                map<Shape, int> start;
                for (auto &[s, v] : src)
                  if (s.h() == h &&
                      (third ? any_of(a.begin(), a.end(),
                                      [&](auto &t) { return possible(s, t); })
                             : a.count(s) != 0)) {
                    int run = 1, prod = 1;
                    for (int i = 1; i < s.h(); i++) {
                      run = s.x[i] == s.x[i - 1] ? run + 1 : 1;
                      prod *= run;
                    }
                    if (prod > (third ? (both ? 96 : 36) : (both ? 72 : 24)) &&
                        !(h == 8 && r == 0 && sec == 0 && prod <= 72))
                      continue;
                    Basis b(s);
                    for (int i = 0; i < 100 && b.cols.empty(); i++)
                      b.generate();
                    if (b.cols.empty())
                      continue;
                    start[s] = basis.size();
                    basis.push_back(std::move(b));
                  }
                if (basis.empty())
                  continue;
                Matrix I(basis.size(), basis.size());
                for (int i = 0; i < I.n; i++)
                  I.a[i][i] = 1;
                Cross cross;
                cross.alternating = alternating;
                cross.enter(g, basis, start);
                vector<Waves> w{sample(g), sample(g)};
                auto val = cross.evaluate(g, w, I);
                for (int i = 0; i < I.n; i++)
                  for (int j = 0; j < 2; j++) {
                    int v = direct(basis[i], g, w[j]);
                    if (alternating && g.p == 1 && g.q == 1)
                      v = md((v - direct(basis[i], g, w[j], true)) * inv(2));
                    if (v != val.a[i][j]) {
                      cerr << basis[i] << " -> " << g << " " << v << " vs "
                           << int(val.a[i][j]) << endl;
                      exit(1);
                    }
                    checks++;
                    hits += !!v;
                    local += !!v;
                  }
                if (local >= (third ? (both ? 66 : 18) : (both ? 64 : 12)))
                  break;
              }
            assert(local > 0);
          }
  cout << "crossed " << checks << " nonzero " << hits << endl;
}

void verify_mixed(int sec, int tar) {
  int checks = 0, hits = 0;
  const bool primary = tar == 100;
  for (int r : primary ? Row{0} : Row{0, 1})
    for (int h : primary ? Row{8} : Row{7, 8})
      if (sec != tar) {
        auto src = dims(100 * r + sec), tgt = dims(100 * r + tar);
        int local = 0;
        for (auto &[g, n] : tgt)
          if (g.h() == h + 1) {
            set<Shape> a;
            Shape active = primary ? Shape{0, 1, 0, g.x} : g;
            for (auto &[k, seq] :
                 crossed(active, sec / 10 + sec % 10, sec % 10))
              a.insert(k.first);
            vector<Basis> basis;
            map<Shape, int> start;
            for (auto &[s, v] : src)
              if (s.h() == h && any_of(a.begin(), a.end(), [&](auto &t) {
                    return possible(s, t);
                  })) {
                int run = 1, prod = 1;
                for (int i = 1; i < s.h(); i++) {
                  run = s.x[i] == s.x[i - 1] ? run + 1 : 1;
                  prod *= run;
                }
                if (prod > (primary ? 72 : 96))
                  continue;
                Basis b(s);
                for (int i = 0; i < 100 && b.cols.empty(); i++)
                  b.generate();
                if (b.cols.empty())
                  continue;
                start[s] = basis.size();
                basis.push_back(std::move(b));
              }
            if (basis.empty())
              continue;
            Matrix I(basis.size(), basis.size());
            for (int i = 0; i < I.n; i++)
              I.a[i][i] = 1;
            Cross cross;
            cross.enter(g, basis, start);
            vector<Waves> w{sample(g), sample(g)};
            auto val = cross.evaluate(g, w, I);
            for (int i = 0; i < I.n; i++)
              for (int j = 0; j < 2; j++) {
                int v = direct(basis[i], g, w[j]);
                if (v != val.a[i][j]) {
                  cerr << basis[i] << " -> " << g << " " << v << " vs "
                       << int(val.a[i][j]) << endl;
                  exit(1);
                }
                checks++;
                hits += !!v;
                local += !!v;
              }
            if (local >= (primary ? 32 : 66))
              break;
          }
        assert(local > 0 || (sec == 30 && r == 1 && h == 7));
      }
  cout << "crossed " << checks << " nonzero " << hits << endl;
}

int main() {
  verify(false);
  gen.seed(128409311);
  verify(true);
  gen.seed(128409311);
  verify(false, true);
  gen.seed(128409311);
  verify(false, false, true);
  gen.seed(128409311);
  verify(true, false, true);
  for (auto [sec, tar] : vector<pair<int, int>>{{20, 11},
                                                {20, 21},
                                                {30, 21},
                                                {10, 21},
                                                {11, 21},
                                                {0, 100},
                                                {10, 100}}) {
    gen.seed(128409311);
    verify_mixed(sec, tar);
  }
}
