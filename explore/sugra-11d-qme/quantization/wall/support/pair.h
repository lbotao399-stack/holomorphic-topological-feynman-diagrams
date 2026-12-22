#pragma once
#include "traces.h"
namespace pair153 {
using Word = unsigned;
Mat product(const Mat &A, const Mat &B) {
  Mat C{};
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < 9; j++) {
      int c = 0;
      for (int k = 0; k < 9; k++)
        c += A[i][k] * B[k][j];
      C[i][j] = mod(c);
    }
  return C;
}
Mat lie(int sample, Word w) {
  if (w < 16)
    return element(sample, w);
  auto a = element(sample, w & 15), b = lie(sample, w >> 4);
  auto c = product(a, b), d = product(b, a);
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < 9; j++)
      c[i][j] = mod(c[i][j] - d[i][j]);
  return c;
}
int choose(int n, int k) {
  int x = 1;
  for (int i = 0; i < k; i++)
    x = x * (n - i) / (i + 1);
  return x;
}
using Block = vector<Word>;
struct Sym {
  vector<Word> labels;
  map<Word, int> ids;
  vector<vector<array<int, 3>>> deps;
  map<Block, int> index;
  vector<int> targets;
  map<int, int> tograd;
  Sym() {
    deps.emplace_back();
    index[{}] = 0;
  }
  int word(Word w) {
    auto [it, fresh] = ids.emplace(w, labels.size());
    if (fresh)
      labels.push_back(w);
    return it->second;
  }
  int add(Block b) {
    if (index.count(b))
      return index[b];
    vector<array<int, 3>> edges;
    for (int i = 0; i < b.size();) {
      int j = i;
      while (j < b.size() && b[i] == b[j])
        j++;
      Block t = b;
      t.erase(t.begin() + i);
      int h = add(t);
      edges.push_back({h, word(b[i]), mod((j - i) * inv(b.size()))});
      i = j;
    }
    int t = deps.size();
    deps.push_back(edges);
    index[b] = t;
    return t;
  }
  int grad(Block b) {
    sort(b.begin(), b.end());
    int t = add(b);
    auto [it, fresh] = tograd.emplace(t, targets.size());
    if (fresh)
      targets.push_back(t);
    return it->second;
  }
  template <int N> void eval(int row, vector<Grad> &G) {
    using Dense = array<array<uint16_t, N>, N>;
    vector<Sparse<N>> op(labels.size());
    for (int j = 0; j < op.size(); j++)
      op[j].make(lie(row, labels[j]));
    vector<Dense> T(deps.size());
    for (int i = 0; i < N; i++)
      T[0][i][i] = 1;
    for (int d = 1; d < deps.size(); d++) {
      auto &W = T[d];
      for (auto edge : deps[d]) {
        auto &A = op[edge[1]];
        auto &V = T[edge[0]];
        unsigned buf[N][N];
        for (int i = 0; i < N; i++)
          for (int j = 0; j < N; j++)
            buf[i][j] = A.diag[i] * V[i][j];
        for (auto [i, l, m] : A.off)
          for (int j = 0; j < N; j++)
            buf[l][j] += m * V[i][j];
        for (int i = 0; i < N; i++)
          for (int j = 0; j < N; j++)
            W[i][j] = mod(W[i][j] + (buf[i][j] % prime) * edge[2]);
      }
    }
    for (int h = 0; h < 81; h++) {
      Mat a{};
      a[h / 9][h % 9] = 1;
      Sparse<N> e;
      e.make(a);
      for (int q = 0; q < targets.size(); q++) {
        auto &V = T[targets[q]];
        int x = 0;
        if (h % 10 == 0)
          for (int j = 0; j < N; j++)
            x += e.diag[j] * V[j][j];
        for (auto [i, l, m] : e.off)
          x += m * V[i][l];
        G[q][h] = mod(G[q][h] + x * (N == 84 ? 2 : 1));
      }
    }
  }
  vector<Grad> run(int row) {
    vector<Grad> G(targets.size());
    eval<81>(row, G);
    eval<84>(row, G);
    return G;
  }
};
using Gcol = map<pair<int, int>, int>;
void project(Block A, Block B, Gcol &v, int sign, Sym &m) {
  map<pair<int, Word>, int> buckets;
  for (auto x : A)
    buckets[{0, x}]++;
  for (auto x : B)
    buckets[{1, x}]++;
  auto rec = [&](auto &&self, auto it, Block &a, Block &b, int r,
                 int weight) -> void {
    if (it == buckets.end()) {
      if (a.size() != 7)
        return;
      int w = mod(weight * (r % 2 ? -1 : 1) * inv(choose(15, 7 - r)));
      pair<int, int> p{m.grad(a), m.grad(b)};
      v[p] = mod(v[p] + w);
      return;
    }
    auto [tag, c] = it->first;
    int n = it->second;
    for (int k = 0; k <= n; k++) {
      if (a.size() + k > 7 || b.size() + n - k > 11)
        continue;
      a.insert(a.end(), k, c);
      b.insert(b.end(), n - k, c);
      self(self, next(it), a, b, r + tag * k, mod(weight * choose(n, k)));
      a.resize(a.size() - k);
      b.resize(b.size() - n + k);
    }
  };
  Block a, b;
  rec(rec, buckets.begin(), a, b, 0, sign);
}
Gcol create(Shape &sh, Sym &m) {
  Gcol v;
  bool pre = sh.q == 18;
  map<pair<Block, Block>, int> forms;
  auto go = [&](auto &&self, int r, int sign) -> void {
    if (r == sh.height.size() || sh.height[r] == 1) {
      int w = sh.height[0];
      Block A, B;
      int k = 0;
      if (pre) {
        A.push_back(sh.lab[0]);
        B.push_back(sh.lab[1]);
      } else {
        int i = w == 4 ? 2 : 1;
        B.push_back(sh.lab[i] + 16 * sh.lab[i + 1]);
        if (w == 4 || sh.height[2] == 2)
          A.push_back(sh.lab[0]);
        else
          B.push_back(sh.lab[0]);
        if (w == 4)
          B.push_back(sh.lab[1]);
      }
      k = w;
      while (k < w + 2 * (sh.height[2] == 2 ? 2 : 1)) {
        A.push_back(sh.lab[k]);
        B.push_back(sh.lab[k + 1]);
        k += 2;
      }
      for (; k < sh.q; k++)
        A.push_back(sh.lab[k]);
      assert(A.size() == 15 && B.size() == 3);
      sort(A.begin(), A.end());
      sort(B.begin(), B.end());
      forms[{A, B}] += sign;
      return;
    }
    int b = sh.base[r], h = sh.height[r];
    auto walk = [&](auto &&w, int j, int s) -> void {
      if (j == h - 1) {
        self(self, r + 1, s);
        return;
      }
      for (int k = j; k < h; k++) {
        swap(sh.lab[b + j], sh.lab[b + k]);
        w(w, j + 1, k == j ? s : -s);
        swap(sh.lab[b + j], sh.lab[b + k]);
      }
    };
    walk(walk, 0, sign);
  };
  go(go, 0, 1);
  for (auto &[q, c] : forms)
    if (c)
      project(q.first, q.second, v, c, m);
  return v;
}
int eval153(const Gcol &g, const vector<Grad> &v) {
  int x = 0;
  for (auto &[key, c] : g)
    if (c)
      x = mod(x + c * inner(v[key.first], v[key.second]));
  return x;
}
} // namespace pair153
