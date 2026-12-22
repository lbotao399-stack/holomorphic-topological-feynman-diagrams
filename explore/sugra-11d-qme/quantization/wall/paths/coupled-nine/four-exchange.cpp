#include "five.hpp"
using namespace five;
using S = array<int, 4>;
struct Block {
  vector<A> out;
  vector<S> in;
};
map<T, Block> blocks4;
void gen(A a, W w, int left, int first) {
  if (chi(w) + 2 * left < 7)
    return;
  if (!left) {
    auto t = weight(w, 6);
    if (is_sorted(t.begin(), t.end()))
      blocks4[t].out.push_back(a);
    return;
  }
  for (int i = first; i < 70; i++) {
    a[6 - left] = i;
    gen(a, w + Q.weight[i], left - 1, i + 1);
  }
}
using Index4 = map<S, int>;
int code(S a) { return ((a[0] * 160 + a[1]) * 70 + a[2]) * 70 + a[3]; }
void setup4() {
  gen({}, W{}, 6, 0);
  for (int i = 0; i < 160; i++)
    for (int j = i; j < 160; j++) {
      auto v = C.weight[i] + C.weight[j];
      if (chi(v) < 3)
        continue;
      for (int k = 0; k < 70; k++) {
        auto z = v + Q.weight[k];
        if (chi(z) < 5)
          continue;
        for (int l = k + 1; l < 70; l++) {
          auto w = z + Q.weight[l];
          if (chi(w) < 7)
            continue;
          auto t = weight(w, 6);
          if (is_sorted(t.begin(), t.end()))
            blocks4[t].in.push_back({i, j, k, l});
        }
      }
    }
}
Row incoming(S a, Index4 &ids) {
  Row r;
  int u = a[0], v = a[1], i = a[2], j = a[3];
  auto put = [&](S v, int z) {
    auto t = ids.emplace(v, ids.size()).first;
    r.emplace_back(t->second, z);
  };
  auto one = [&](int a, int b) {
    for (auto [h, z] : CQ[a][i])
      put({b, h, j, 0}, z);
    for (auto [h, z] : CQ[a][j])
      put({b, h, i, 0}, -z);
    for (auto [h, z] : QQ[i][j])
      if (h != a)
        put({b, min(a, h), max(a, h), 1}, h < a ? z : -z);
  };
  one(u, v);
  one(v, u);
  return r;
}
vector<pair<A, int>> perms;
void order() {
  A a{0, 1, 2, 3, 4, 5};
  do {
    if (a[0] > a[1] || a[2] > a[3] || a[0] > a[2] || a[4] > a[5])
      continue;
    int s = 1;
    for (int i = 0; i < 6; i++)
      for (int j = i + 1; j < 6; j++)
        if (a[i] > a[j])
          s = -s;
    perms.emplace_back(a, s);
  } while (next_permutation(a.begin(), a.begin() + 6));
  assert(perms.size() == 45);
}
void outgoing(A a, unordered_map<int, int> &idx, Row &r) {
  r.clear();
  for (auto [t, s] : perms) {
    int i = a[t[4]], j = a[t[5]];
    for (auto [x, z] : QQ[a[t[0]]][a[t[1]]])
      for (auto [y, w] : QQ[a[t[2]]][a[t[3]]])
        r.emplace_back(idx.at(code({min(x, y), max(x, y), i, j})), z * w * s);
  }
}
int main() {
  init();
  order();
  setup4();
  int ss = 0, tt = 0, ii = 0, kk = 0;
  for (auto &[w, G] : blocks4) {
    int n = G.in.size();
    if (!n)
      continue;
    Index4 ids;
    vector<Row> B;
    unordered_map<int, int> idx;
    for (auto a : G.in) {
      B.push_back(incoming(a, ids));
      idx[code(a)] = idx.size();
    }
    Sparse g(n, 256), b(ids.size(), ids.size());
    for (int i = 0; i < n; i++) {
      int z = b.rank;
      b.add(B[i]);
      if (b.rank > z)
        g.add({{i, 1}});
    }
    Row r;
    for (auto a : G.out) {
      outgoing(a, idx, r);
      g.add(r);
      if (g.rank == n)
        break;
    }
    int miss = n - g.rank;
    if (miss) {
      Residual m;
      m.build(g);
      m.witness(g);
      for (auto a : G.out) {
        outgoing(a, idx, r);
        m.push(g, r);
        if (m.rank == m.m)
          break;
      }
      miss -= m.rank;
    }
    ss += n;
    tt += G.out.size();
    ii += b.rank;
    kk++;
    assert(miss == 0);
  }
  assert(kk == 104 && ss == 94671 && tt == 469013 && ii == 12499);
  cout << "Exchange weights " << kk << " variables " << ss << " tests " << tt
       << " incoming " << ii << endl;
}
