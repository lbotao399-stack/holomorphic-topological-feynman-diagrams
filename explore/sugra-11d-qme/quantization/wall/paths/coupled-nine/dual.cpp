// Compatibility and the incoming action for two active vector rows.
#include "../eight-transport/brackets.hpp"
#include <unordered_map>
static_assert(NFIELD == 2 || NFIELD == 3);
using A = array<int, 4>;
using T = array<int, 3>;
int DD, PP;
Row act4[5][70];
void create() {
  init();
  for (int i = 0; i < 70; i++)
    for (int j = 0; j < 5; j++) {
      auto &r = act4[j][i];
      for (auto &[m, z] : Q.terms[i]) {
        Mon y = m;
        if (y.out == j) {
          y.out = 3;
          int s = Q.ids[y.id()];
          if (s >= 0)
            r.emplace_back(s, z);
        }
        y = m;
        if (y.p[3] > 0) {
          int w = -y.p[3] * z;
          y.p[3]--;
          y.p[j]++;
          int s = Q.ids[y.id()];
          if (s >= 0)
            r.emplace_back(s, w);
        }
      }
      compact(r);
    }
}
int q5[70], c5[160], d5[315];
// The symmetric power uses sym copies of the fifth label. Rows four and five
// have polarizations f and g.
struct L {
  int sym, f, g;
  A q{};
  int m5 = 0;
  uint64_t key() const {
    uint64_t r = sym * 25 + f * 5 + g;
    for (int z : q)
      r = r * 180 + z;
    return r;
  }
};
// The Jacobi variables are the next Lie differential on B.
enum Kind { U, V, H, B, OUT, JA, JB };
struct Block {
  vector<L> ls[7];
  unordered_map<uint64_t, int> ids[7];
  int at(Kind k, L a) {
    auto &tt = ids[k];
    auto p = tt.find(a.key());
    if (p == tt.end()) {
      cerr << "missing " << int(k) << " m " << a.m5 << " " << a.sym << ","
           << a.f << "," << a.g << " " << a.q[0] << "," << a.q[1] << ","
           << a.q[2] << endl;
      abort();
    }
    return p->second;
  }
  void id(Kind k, int off) {
    int i = off;
    for (auto &t : ls[k])
      ids[k].emplace(t.key(), i++);
  }
  void clean() {
    for (int i = 0; i < 7; i++)
      ids[i].clear();
  }
};
map<T, Block> tests;
// Keep the lowest orders through one on the fifth row of H.
void add(Kind k, L x, W w, int z) {
  int hi = k == U ? 2 : k == H || k == V ? 1 : 0;

  if (DD + z + (x.f == 4) > hi)
    return;
  w = w + unit(x.f) + unit(x.g);
  if (w[0] > w[1] || w[1] > w[2])
    return;
  T key = {w[0], w[1], w[2]};
  for (x.sym = 0; x.sym <= PP; x.sym++) {
    x.m5 = DD + (x.f == 4) + x.sym + z;
    if (x.m5 > hi)
      continue;
    auto &r = tests[key];
    r.ls[k].push_back(x);
  }
}
void fill() {
  for (int i = 0; i < 70; i++) {
    auto t = Q.weight[i];
    q5[i] = -1 - accumulate(t.begin(), t.end(), 0);
  }
  for (int i = 0; i < 160; i++) {
    auto t = C.weight[i];
    c5[i] = -2 - accumulate(t.begin(), t.end(), 0);
  }
  for (int i = 0; i < 315; i++) {
    auto t = D.weight[i];
    d5[i] = -3 - accumulate(t.begin(), t.end(), 0);
  }
  for (int f : {0, 1, 2, 4})
    for (int g = 0; g < 4; g++) {
      if constexpr (NFIELD == 2) {
        for (int i = 0; i < 70; i++) {
          add(U, {0, f, g, {i}}, Q.weight[i], q5[i]);
          for (int j = i + 1; j < 70; j++) {
            W w = Q.weight[i] + Q.weight[j];
            int z = q5[i] + q5[j];
            add(H, {0, f, g, {i, j}}, w, z);
            for (int k = j + 1; k < 70; k++)
              add(OUT, {0, f, g, {i, j, k}}, w + Q.weight[k], z + q5[k]);
          }
          for (int j = 0; j < 160; j++)
            add(B, {0, f, g, {j, i}}, Q.weight[i] + C.weight[j], q5[i] + c5[j]);
        }
        for (int j = 0; j < 160; j++)
          add(V, {0, f, g, {j}}, C.weight[j], c5[j]);
        for (int j = 0; j < 315; j++)
          add(JA, {0, f, g, {j}}, D.weight[j], d5[j]);
        continue;
      }
      for (int i = 0; i < 70; i++) {
        for (int j = i + 1; j < 70; j++) {
          W w = Q.weight[i] + Q.weight[j];
          int z = q5[i] + q5[j];
          add(U, {0, f, g, {i, j}}, w, z);
          for (int a = 0; a < 160; a++) {
            if (z + c5[a] + DD <= 0)
              add(B, {0, f, g, {a, i, j}}, w + C.weight[a], z + c5[a]);
          }
          for (int k = j + 1; k < 70; k++) {
            W w2 = w + Q.weight[k];
            int h = z + q5[k];
            add(H, {0, f, g, {i, j, k}}, w2, h);
            for (int l = k + 1; l < 70; l++)
              if (h + q5[l] + DD <= 0)
                add(OUT, {0, f, g, {i, j, k, l}}, w2 + Q.weight[l], h + q5[l]);
          }
        }
        for (int j = 0; j < 160; j++)
          add(V, {0, f, g, {j, i}}, Q.weight[i] + C.weight[j], q5[i] + c5[j]);
        for (int j = 0; j < 315; j++)
          add(JA, {0, f, g, {j, i}}, Q.weight[i] + D.weight[j], q5[i] + d5[j]);
      }
      for (int i = 0; i < 160; i++)
        for (int j = i + 1; j < 160; j++)
          add(JB, {0, f, g, {i, j}}, C.weight[i] + C.weight[j], c5[i] + c5[j]);
    }
}
// Matrix unit R_aj for a in {3,4} acting on all inputs, multiplied by two.
template <int K, class F> void unitmove(L x, int a, int j, int z, F emit) {
  if (a == j)
    emit(x, 2 * z * (DD + (a == 4 ? x.sym : PP - x.sym)));
  else if (j >= 3) {
    int t = j == 4 ? x.sym : PP - x.sym;
    if (t) {
      auto y = x;
      y.sym += a == 4 ? 1 : -1;
      emit(y, 2 * z * t);
    }
  }
  if (x.f == j) {
    auto y = x;
    y.f = a;
    emit(y, 2 * z);
  }
  if (x.g == j) {
    auto y = x;
    y.g = a;
    emit(y, 2 * z);
  }
  for (int i = 0; i < K; i++)
    for (auto [h, r] : (a == 4 ? act : act4)[j][x.q[i]]) {
      auto y = x;
      y.q[i] = h;
      emit(y, z * r);
    }
}
// Hessian and vector polarization corrections for one quadratic field.
template <int K> void moveq(Block &e, Row &r, L x, int i, int sign) {
  auto last = [&](L y, int w) {
    if (y.f == 3 || y.g == 4)
      return;
    for (int j = 1; j < K; j++)
      for (int k = j; k > 0; k--) {
        if (y.q[k - 1] == y.q[k])
          return;
        if (y.q[k - 1] < y.q[k])
          break;
        swap(y.q[k - 1], y.q[k]);
        w = -w;
      }
    constexpr Kind which = K == NFIELD - 1 ? U : H;
    auto p = e.ids[which].find(y.key());
    assert(p != e.ids[which].end());
    r.emplace_back(p->second, w);
  };
  auto mon = [&](int a, int b, int c, int w) {
    if (a >= 3) {
      unitmove<K>(x, a, c, w,
                  [&](L y, int t) { unitmove<K>(y, a, b, t, last); });
      if (a == b)
        unitmove<K>(x, a, c, -2 * w, last);
    }
    if (x.f == b) {
      L y = x;
      y.f = a;
      unitmove<K>(y, 3, c, -2 * w, last);
    }
    if (x.f == c) {
      L y = x;
      y.f = a;
      unitmove<K>(y, 3, b, -2 * w, last);
    }
    if (x.g == b) {
      L y = x;
      y.g = a;
      unitmove<K>(y, 4, c, -2 * w, last);
    }
    if (x.g == c) {
      L y = x;
      y.g = a;
      unitmove<K>(y, 4, b, -2 * w, last);
    }
  };
  auto [a, b, c] = qbs[i];
  mon(a, b, c, 2 * sign);
  if (a == b)
    mon(c, c, c, -sign);
  if (a == c)
    mon(b, b, b, -sign);
}
// Alternating action on K quadratic slots, with the additional cubic-bracket
// term.
template <int K> void delta(Block &e, Row &r, L x) {
  r.clear();
  for (int i = 0; i < K + 1; i++) {
    L y = x;
    y.q = {};
    int u = 0;
    for (int j = 0; j <= K; j++)
      if (i != j)
        y.q[u++] = x.q[j];
    moveq<K>(e, r, y, x.q[i], (i % 2 ? -1 : 1));
    for (int j = i + 1; j <= K; j++) {
      y.q = {};
      u = 1;
      for (int k = 0; k <= K; k++)
        if (k != i && k != j)
          y.q[u++] = x.q[k];
      for (auto [a, z] : QQ[x.q[i]][x.q[j]]) {
        y.q[0] = a;
        int k = e.at(K == NFIELD - 1 ? V : B, y);
        r.emplace_back(k, (i + j) % 2 ? z : -z);
      }
    }
  }
}
void jcol(Block &e, Row &r, L x) {
  r.clear();
  int c = x.q[0], i = x.q[1], j = x.q[2];
  L y = x;
  if constexpr (NFIELD == 2) {
    for (auto [t, z] : CQ[c][i]) {
      y.q = {t};
      r.emplace_back(e.at(JA, y), z);
    }
    return;
  }
  for (auto [t, z] : CQ[c][i]) {
    y.q = {t, j};
    r.emplace_back(e.at(JA, y), z);
  }
  for (auto [t, z] : CQ[c][j]) {
    y.q = {t, i};
    r.emplace_back(e.at(JA, y), -z);
  }
  for (auto [t, z] : QQ[i][j])
    if (t != c) {
      y.q = {min(t, c), max(t, c)};
      r.emplace_back(e.at(JB, y), t < c ? z : -z);
    }
}
int main(int argc, char **argv) {
  assert(argc == 3);
  DD = atoi(argv[1]);
  PP = atoi(argv[2]);
  assert(DD >= 3 && DD <= 2 * NFIELD && PP >= 0 && DD + PP <= 7);
  create();
  fill();
  int N = 0, nb = 0, tot = 0, hin = 0, jin = 0, res = 0, mx = 0, rr = 0;
  for (auto &[w, s] : tests) {
    if (!any_of(s.ls[H].begin(), s.ls[H].end(), [](L t) { return t.m5 <= 0; }))
      continue;
    int n = s.ls[H].size() + s.ls[B].size(),
        ix = s.ls[U].size() + s.ls[V].size(),
        jx = s.ls[JA].size() + s.ls[JB].size();
    s.id(B, 0);
    s.id(H, s.ls[B].size());
    s.id(U, 0);
    s.id(V, s.ls[U].size());
    s.id(JA, 0);
    s.id(JB, s.ls[JA].size());
    Sparse g(n, 256), inc(ix, ix), jc(jx, jx);
    Row r;
    for (auto &x : s.ls[B]) {
      jcol(s, r, x);
      int p = jc.rank;
      jc.add(r);
      if (jc.rank != p)
        g.add({{s.at(B, x), 1}});
    }
    for (int d : {-3, -2, -1, 0, 1})
      for (auto &x : s.ls[H])
        if (x.m5 == d) {
          delta<NFIELD - 1>(s, r, x);
          int p = inc.rank;
          inc.add(r);
          if (inc.rank != p)
            g.add({{s.at(H, x), 1}});
        }
    int p = g.rank;
    for (auto &x : s.ls[OUT]) {
      delta<NFIELD>(s, r, x);
      g.add(r);
    }
    int rem = n - g.rank;
    if (rem < 3400 && rem > 0) {
      Residual e;
      e.build(g);
      e.witness(g);
      for (auto &x : s.ls[OUT]) {
        delta<NFIELD>(s, r, x);
        e.push(g, r);
        if (e.rank == rem)
          break;
      }
      rem -= e.rank;
    }
    assert(rem == 0);
    N++;
    nb += s.ls[B].size();
    tot += n;
    hin += inc.rank;
    jin += jc.rank;
    res += rem;
    mx = max(mx, n);
    rr += n - rem - p;
    s.clean();
  }
  cout << "two-row " << NFIELD << " d " << DD << " p " << PP << " weights " << N
       << " H " << tot - nb << " B " << nb << " J " << jin << " in " << hin
       << " rank " << rr << " residual " << res << " mx " << mx << endl;
}
