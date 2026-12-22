#pragma once
#include "five.hpp"
namespace five {
#ifdef ALL_TRIPLE
constexpr bool all_triple = true;
#else
constexpr bool all_triple = false;
#endif
using Label0 = pair<int, int>;
using Ch = vector<Label0>;
struct Extra {
  vector<W> weight;
  vector<vector<pair<Mon, int>>> terms;
  vector<int> id;
  Extra(int deg) {
    id.resize(5 * 7776, -1);
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < (deg ? 5 : 1); j++) {
        if (deg && i == j && i == 4)
          continue;
        Mon x{i, {}};
        if (deg)
          x.p[j]++;
        weight.push_back(x.weight());
        id[x.id()] = terms.size();
        vector<pair<Mon, int>> z{{x, 1}};
        if (deg && i == j) {
          Mon y{4, {}};
          y.p[4]++;
          z.emplace_back(y, -1);
        }
        terms.push_back(z);
      }
  }
};
Extra L0(0), L1(1);
const vector<W> &weights(int d) {
  return d == 0   ? L0.weight
         : d == 1 ? L1.weight
         : d == 2 ? Q.weight
         : d == 3 ? C.weight
                  : D.weight;
}
const vector<pair<Mon, int>> &terms(Label0 x) {
  auto [d, i] = x;
  return d == 0   ? L0.terms[i]
         : d == 1 ? L1.terms[i]
         : d == 2 ? Q.terms[i]
         : d == 3 ? C.terms[i]
                  : D.terms[i];
}
int proj(int d, int i) {
  return d == 0   ? L0.id[i]
         : d == 1 ? L1.id[i]
         : d == 2 ? Q.ids[i]
         : d == 3 ? C.ids[i]
                  : D.ids[i];
}
// Lie boundary on positive nonlinear fields with one final adjoint
// coefficient of order zero, one, two or three.
Row augrow(const Ch &c, map<Ch, int> &ids) {
  Row r;
  int n = int(c.size()) - 1;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j <= n; j++) {
      int d = c[i].first + c[j].first - 1;
      auto &u0 = terms(c[i]);
      auto &v0 = terms(c[j]);
      auto term = [&](Mon u, Mon v, int h) {
        int k = v.p[u.out];
        if (!k)
          return;
        for (int l = 0; l < 5; l++)
          v.p[l] += u.p[l];
        v.p[u.out]--;
        int a = proj(d, v.id());
        if (a < 0)
          return;
        Ch w;
        int z = h * k * 144 / (u0[0].second * v0[0].second);
        int s = j == n ? (i % 2 ? -1 : 1) : ((i + j) % 2 ? 1 : -1);
        if (j < n)
          w.emplace_back(d, a);
        for (int l = 0; l < n; l++)
          if (l != i && l != j)
            w.push_back(c[l]);
        for (int l = 1; l < int(w.size()); l++) {
          for (int g = l; g > 0; g--) {
            if (w[g] == w[g - 1])
              return;
            if (w[g] > w[g - 1])
              break;
            swap(w[g], w[g - 1]);
            s = -s;
          }
        }
        w.push_back(j == n ? Label0{d, a} : c[n]);
        auto it = ids.emplace(w, ids.size()).first;
        r.emplace_back(it->second, s * z);
      };
      for (auto &[u, g] : u0)
        for (auto &[v, h] : v0) {
          term(u, v, g * h);
          term(v, u, -g * h);
        }
    }
  compact(r);
  return r;
}
struct Aug {
  vector<Ch> rows[4];
  vector<Row> cycles;
  int dim = 0;
};
map<T, Aug> base[4];
void auggen(int n, vector<int> sig, int i, Ch z, W w) {
  if (i == int(sig.size())) {
    T t = weight(w, n - 1);
    if ((all_triple || t[0] <= -2) && is_sorted(t.begin(), t.end()))
      base[n][t].rows[n + 1 - sig.size()].push_back(z);
    return;
  }
  int d = sig[i];
  int a = i < int(sig.size()) - 1 && i > 0 && sig[i - 1] == d
              ? z.back().second + 1
              : 0;
  for (int j = a; j < int(weights(d).size()); j++) {
    z.emplace_back(d, j);
    auggen(n, sig, i + 1, z, w + weights(d)[j]);
    z.pop_back();
  }
}
void auginit() {
  init();
  for (int n = 1; n <= 3; n++) {
    for (int i = 0; i <= n; i++) {
      vector<int> p(i, 2);
      p.push_back(n - i);
      auggen(n, p, 0, {}, W{});
    }
    if (n >= 2)
      auggen(n, {3, n - 2}, 0, {}, W{});
    if (n >= 3) {
      auggen(n, {2, 3, 0}, 0, {}, W{});
      auggen(n, {4, 0}, 0, {}, W{});
    }
    int miss = 0, tot = 0, z = 0;
    for (auto &[t, s] : base[n]) {
      int rank = 0;
      for (int i = n - 1; i >= 0; i--) {
        map<Ch, int> ids;
        int m = s.rows[i + 1].size();
        Sparse g(m, m);
        for (auto &c : s.rows[i]) {
          Row r = augrow(c, ids);
          assert(int(ids.size()) <= m);
          g.add(r);
        }
        if (m - rank - g.rank) {
          cout << "n " << n << " w";
          for (int j : t)
            cout << " " << j;
          cout << " level " << i << " dims " << s.rows[i].size() << " " << m
               << " ranks " << rank << " " << g.rank << " missing "
               << m - rank - g.rank << endl;
          miss += m - rank - g.rank;
        }
        rank = g.rank;
      }
      s.dim = s.rows[0].size() - rank;
      tot += s.rows[0].size();
      z += s.dim;
    }
    assert(!miss);
    cout << "Augmented degree " << n << " types " << base[n].size() << " input "
         << tot << " cycles " << z << " miss " << miss << endl;
  }
}
} // namespace five
