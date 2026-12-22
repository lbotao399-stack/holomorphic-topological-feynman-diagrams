#include "triple-low.hpp"
namespace five {
vector<Row> augker(const vector<Ch> &S) {
  map<Ch, int> ids;
  int n = S.size();
  vector<Row> rr;
  for (int i = 0; i < n; i++) {
    auto row = augrow(S[i], ids);
    rr.resize(ids.size());
    for (auto [j, z] : row)
      rr[j].emplace_back(i, z);
  }
  Sparse g(n, n);
  for (auto &r : rr)
    g.add(r);
  vector<Row> out;
  vector<int> v(n);
  for (int j = 0; j < n; j++)
    if (g.A[j].empty()) {
      fill(v.begin(), v.end(), 0);
      v[j] = 1;
      for (int i = j - 1; i >= 0; i--)
        if (!g.A[i].empty()) {
          int64_t z = 0;
          for (auto [q, c] : g.A[i])
            z += c * v[q];
          v[i] = mod(-z);
        }
      Row r;
      for (int i = 0; i <= j; i++)
        if (v[i])
          r.emplace_back(i, v[i]);
      out.push_back(r);
    }
  stable_sort(out.begin(), out.end(),
              [](auto &x, auto &y) { return x.size() < y.size(); });
  return out;
}
int augmultiplicity(W w, int n, bool full) {
  W p = {0, 1, 2, 3};
  int h = 0;
  do {
    int s = 1;
    W a = w;
    for (int j = 0; j < 4; j++) {
      a[j] += j - p[j];
      for (int i = 0; i < j; i++)
        if (p[i] > p[j])
          s = -s;
    }
    for (int f = 0; f < 4; f++) {
      W b = a;
      b[f]--;
      T t = weight(b, n - 1);
      sort(t.begin(), t.end());
      assert(all_triple || t[0] <= -2);
      auto it = base[n].find(t);
      if (it != base[n].end())
        h += s * (full ? int(it->second.rows[0].size()) : it->second.dim);
    }
  } while (next_permutation(p.begin(), p.end()));
  return h;
}
void aughighest(const List &S, Sparse &g, int n) {
  for (int i = 0; i < 3; i++) {
    int j = i + 1;
    map<A, Row> rows;
    int h = 0;
    for (auto a : S.v) {
      for (int l : {0, 7})
        if (a[l] == i) {
          auto b = a;
          b[l] = j;
          rows[b].emplace_back(h, 2);
        }
      for (int k = 1; k <= n; k++)
        for (auto [x, z] : pre[i][j][a[k]]) {
          auto b = a;
          b[k] = x;
          int s = sign(b, n);
          if (s)
            rows[b].emplace_back(h, z * s);
        }
      h++;
    }
    for (auto &[k, r] : rows)
      g.add(r);
  }
}
// The extra constant vector occupies label 7.
template <class F> void augop(A a, int j, int z, int d, int n, F f) {
  unitop(a, j, z, d, n, f);
  if (a[7] == j) {
    a[7] = 4;
    f(a, 2 * z);
  }
}
void augdiff(const List &l, Row &r, A a, int x, int z, int d, int n) {
  auto emit = [&](A b, int q) {
    if (b[0] != 4)
      place(l, r, b, q, n);
  };
  auto mon = [&](int i, int j, int k, int h) {
    if (i == 4) {
      augop(a, k, h, d, n, [&](A b, int q) { augop(b, j, q, d, n, emit); });
      if (i == j)
        augop(a, k, -2 * h, d, n, emit);
    } else {
      auto b = a;
      b[0] = i;
      if (a[0] == j)
        augop(b, k, -2 * h, d, n, emit);
      if (a[0] == k)
        augop(b, j, -2 * h, d, n, emit);
    }
  };
  auto [i, j, k] = qbs[x];
  mon(i, j, k, 2 * z);
  if (i == j)
    mon(k, k, k, -z);
  if (i == k)
    mon(j, j, j, -z);
}
struct AugTest {
  int f, n;
  T perm;
  Aug *src;
  AugTest(T t, int f, int n) : f(f), n(n) {
    perm = {0, 1, 2, 3, 4};
    stable_sort(perm.begin(), perm.end(),
                [&](int a, int b) { return t[a] < t[b]; });
    sort(t.begin(), t.end());
    src = &base[n].at(t);
  }
  void act(int h, List &L, int d, Row &r) {
    r.clear();
    Row z;
    for (auto [q, t] : src->cycles[h]) {
      auto &x = src->rows[0][q];
      A a{};
      a[0] = f;
      a[7] = perm[x.back().second];
      for (int j = 1; j <= n; j++)
        a[j] = makeperm(perm, x[j - 1].second);
      z.clear();
      for (int j = 1; j <= n; j++) {
        auto b = omit(a, j);
        b[7] = a[7];
        augdiff(L, z, b, a[j], j % 2 ? 1 : -1, d, n - 1);
      }
      for (auto [i, w] : z)
        r.emplace_back(i, mod(int64_t(w) * t));
    }
  }
};
void auget() {
  auginit();
  prepare();
  for (int n : {2, 3})
    for (auto &[t, s] : base[n]) {
      s.cycles = augker(s.rows[0]);
      assert(int(s.cycles.size()) == s.dim);
    }
  for (int f = 0; f < 4; f++)
    for (int c = 0; c < 5; c++) {
      W e = unit(f) + unit(c);
      for (int i = 0; i < 70; i++) {
        auto w = e + Q.weight[i];
        A a{};
        a[0] = f;
        a[1] = i;
        a[7] = c;
        if (first(w) && (all_triple || w[0] <= -2))
          bands[1][w].v.push_back(a);
        for (int j = i + 1; j < 70; j++) {
          auto v = w + Q.weight[j];
          A b = a;
          b[2] = j;
          if (first(v) && (all_triple || v[0] <= -2))
            bands[2][v].v.push_back(b);
        }
      }
    }
}
void augrun() {
  auget();
  int ck = 0;
  for (int n : {1, 2})
    for (auto &[w, L] : bands[n]) {
      int dim = augmultiplicity(w, n, true),
          target = augmultiplicity(w, n, false);
      int k0 = (w == W{0, 0, 0, 1} || w == W{0, 0, 0, 2} || w == W{0, 0, 1, 1});
      if (n == 1)
        target -= k0;
      else
        target -= augmultiplicity(w, 1, false) - k0;
      assert(dim >= target && target >= 0);
      if (!target)
        continue;
      L.start();
      vector<AugTest> ts;
      for (int f = 0; f < 4; f++) {
        auto a = w;
        a[f]--;
        auto t = weight(a, n), u = t;
        sort(u.begin(), u.end());
        if (base[n + 1].count(u))
          ts.emplace_back(t, f, n + 1);
      }
      int lo = all_triple
                   ? max({2, -w[0], 4 + accumulate(w.begin(), w.end(), 0)})
                   : max({n, 7 + w[0], 4 + accumulate(w.begin(), w.end(), 0)});
      for (int d = lo; d <= 12; d++) {
        ck++;
        int N = size(L);
        Sparse g(N, N);
        aughighest(L, g, n);
        assert(g.rank + dim == N);
        int need = N - dim + target;
        Row r;
        for (int h = 0; g.rank < need; h++) {
          bool any = false;
          for (auto &t : ts)
            if (h < int(t.src->cycles.size())) {
              any = true;
              t.act(h, L, d, r);
              g.add(r);
              if (g.rank == need)
                break;
            }
          if (!any)
            break;
        }
        assert(g.rank == need);
        if (g.rank != need) {
          cout << "failure " << n << " w";
          for (int i : w)
            cout << " " << i;
          cout << " d " << d << " dim " << dim << " target " << target
               << " missing " << need - g.rank << endl;
        }
      }
    }
  assert(ck == (all_triple ? 865 : 496));
  cout << "Constant tests " << ck << endl;
}
} // namespace five

int main() { five::augrun(); }
