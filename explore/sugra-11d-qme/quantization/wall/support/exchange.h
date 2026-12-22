#pragma once
#include "traces.h"
// The adjoint exchange on End(C^9)+Lambda^3+(Lambda^3)^*.

namespace exchange {
using Vec = vector<int>;
using Edges = vector<array<int, 3>>;
const int dims[3] = {81, 84, 84};
const int offset[3] = {0, 81 * 81, 81 * 81 + 84 * 84};
const int total = 81 * 81 + 2 * 84 * 84;
using Block = array<Edges, 3>;
struct Lie {
  // rep[b][t] describes the action from sector t into sector t+degree(b).
  array<Block, 249> rep;
  static int degree(int b) { return b < 81 ? 0 : b < 165 ? 1 : 2; }
  static int dual(int b) {
    return b < 81 ? 9 * (b % 9) + b / 9 : b < 165 ? b + 84 : b - 84;
  }
  static void put(Edges &e, int i, int j, int x) {
    if (mod(x))
      e.push_back({i, j, mod(x)});
  }
  Lie() {
    vector<int> mask;
    int index[512]{};
    for (int i = 0; i < 9; i++)
      for (int j = i + 1; j < 9; j++)
        for (int k = j + 1; k < 9; k++) {
          int a = (1 << i) | (1 << j) | (1 << k);
          index[a] = mask.size();
          mask.push_back(a);
        }
    for (int b = 0; b < 81; ++b) {
      Mat A{};
      A[b / 9][b % 9] = 1;
      Sparse<81> p;
      p.make(A);
      for (int j = 0; j < 81; j++)
        put(rep[b][0], j, j, p.diag[j]);
      for (auto t : p.off)
        rep[b][0].push_back(t);
      Sparse<84> q;
      q.make(A);
      for (int j = 0; j < 84; j++)
        put(rep[b][1], j, j, q.diag[j] - (b % 10 == 0 ? inv(3) : 0));
      for (auto t : q.off)
        rep[b][1].push_back(t);
      for (auto [i, j, z] : rep[b][1]) {
        put(rep[b][2], j, i, -z);
        put(rep[81 + j][0], i, b, -z);
        put(rep[165 + i][0], j, b, z);
        put(rep[81 + j][2], dual(b), i, z);
        put(rep[165 + i][1], dual(b), j, -z);
      }
    }
    for (int i = 0; i < 84; i++)
      for (int j = 0; j < 84; j++)
        if (!(mask[i] & mask[j])) {
          int s = 1;
          for (int t = 0; t < 9; t++)
            if ((mask[i] >> t & 1) &&
                __builtin_parity(mask[j] & ((1 << t) - 1)))
              s = -s;
          int k = index[511 ^ mask[i] ^ mask[j]];
          for (int t = 0; t < 9; t++)
            if (((mask[i] | mask[j]) >> t & 1) &&
                __builtin_parity(mask[k] & ((1 << t) - 1)))
              s = -s;
          put(rep[81 + i][1], k, j, s);
          put(rep[165 + i][2], k, j, -s);
        }
  }
};
struct Exchange {
  vector<vector<pair<int, int>>> terms;
  Exchange() {
    Lie a;
    terms.resize(total);
    for (int s = 0; s < 2; s++) {
      for (int b = 0; b < 249; b++) {
        int t = (s + 3 - Lie::degree(b)) % 3;
        for (auto [i, k, m] : a.rep[b][t])
          for (auto [l, j, h] : a.rep[Lie::dual(b)][s]) {
            int v = offset[t] + k * dims[t] + l,
                w = offset[s] + i * dims[s] + j;
            terms[w].push_back({v, mod(m * h)});
          }
      }
    }
    for (auto &r : terms) {
      sort(r.begin(), r.end());
      int pos = 0;
      for (int j = 0; j < r.size();) {
        int k = j, x = 0;
        while (k < r.size() && r[k].first == r[j].first)
          x += r[k++].second;
        if (mod(x))
          r[pos++] = {r[j].first, mod(x)};
        j = k;
      }
      r.resize(pos);
    }
  }
  Vec phi(const Vec &v) const {
    Vec q(total);
    for (int i = 0; i < offset[2]; i++) {
      long long x = 0;
      for (auto [j, m] : terms[i])
        x += m * v[j];
      q[i] = mod(x);
    }
    for (int i = 0; i < 84; i++)
      for (int j = 0; j < 84; j++)
        q[offset[2] + i * 84 + j] = q[offset[1] + j * 84 + i];
    return q;
  }
  void check() const {
    Vec unit(total);
    for (int t = 0; t < 3; t++)
      for (int i = 0; i < dims[t]; i++)
        unit[offset[t] + i * dims[t] + i] = 1;
    auto a = phi(unit);
    for (int i = 0; i < 81; i++)
      for (int j = 0; j < 81; j++) {
        assert(
            a[81 * i + j] ==
            mod(60 * ((i == j) - ((i % 10 == 0 && j % 10 == 0) ? inv(9) : 0))));
      }
    for (int i = offset[1]; i < total; i++)
      assert(a[i] == 60 * unit[i]);
    long long n = 0;
    for (auto &v : terms)
      n += v.size();
    assert(n > 0);
  }
};
template <int N> using MatN = array<array<uint16_t, N>, N>;
// Multiply on the right in ordinary matrix coordinates.
template <int N> MatN<N> times(const MatN<N> &V, const Sparse<N> &A) {
  unsigned buf[N][N];
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      buf[j][i] = A.diag[j] * V[i][j];
  for (auto [i, j, m] : A.off)
    for (int k = 0; k < N; k++)
      buf[j][k] += m * V[k][i];
  MatN<N> out{};
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      out[i][j] = buf[j][i] % prime;
  return out;
}
template <int N> void left(int sample, vector<Vec> &out) {
  Sparse<N> x, y;
  x.make(element(sample, 1));
  y.make(element(sample, 2));
  vector<MatN<N>> a(1);
  for (int i = 0; i < N; i++)
    a[0][i][i] = 1;
  for (int d = 1; d <= 6; d++) {
    vector<MatN<N>> b(d + 1);
    for (int j = 0; j < d; j++) {
      auto m = times<N>(a[j], x), n = times<N>(a[j], y);
      for (int l = 0; l < N; l++)
        for (int k = 0; k < N; k++) {
          b[j][l][k] = mod(b[j][l][k] + m[l][k]);
          b[j + 1][l][k] = n[l][k];
        }
    }
    a.swap(b);
  }
  int o = N == 81 ? 0 : offset[1];
  for (int j = 0; j <= 6; j++) {
    int z = inv(array<int, 7>{1, 6, 15, 20, 15, 6, 1}[j]);
    for (int i = 0; i < N; i++)
      for (int k = 0; k < N; k++) {
        int h = mod(z * a[j][i][k]);
        out[j][o + i * N + k] = h;
        if (N == 84)
          out[j][offset[2] + k * N + i] = h;
      }
  }
}
void polynomial(const vector<Vec> &v, const Exchange &e) {
  for (int j = 0; j < 7; j++) {
    auto q = e.phi(v[j]), r = e.phi(q);
    long long tr = 0;
    for (int s = 0; s < 3; s++)
      for (int i = 0; i < dims[s]; i++)
        tr += v[j][offset[s] + i * dims[s] + i];
    int z = mod(12 * tr);
    for (int i = 0; i < 81; i++)
      for (int k = 0; k < 81; k++) {
        int u = 81 * i + k;
        assert(r[u] == mod(10 * q[u] + 24 * v[j][u] +
                           z * ((i == k) -
                                ((i % 10 == 0 && k % 10 == 0) ? inv(9) : 0))));
      }
    for (int k = offset[1]; k < offset[2]; k++)
      assert(r[k] == mod(10 * q[k] + 24 * v[j][k] +
                         ((k - offset[1]) % 85 == 0 ? z : 0)));
  }
}
} // namespace exchange

namespace exchange {
struct Trie {
  struct Node {
    array<int, 4> child{};
    vector<pair<int, int>> eval;
  };
  vector<Node> T{1};
  int add(U w) {
    if (w == 0)
      return 0;
    int u = add(w >> 3);
    if (!T[u].child[w & 7]) {
      T[u].child[w & 7] = T.size();
      T.emplace_back();
    }
    return T[u].child[w & 7];
  }
  map<pair<int, U>, int> idx;
  pair<int, int> mark(int j, U b) {
    U c = reverseword(b);
    if (b == c)
      return {0, 0};
    int s = 1;
    if (b > c) {
      swap(b, c);
      s = -1;
    }
    auto [it, fresh] = idx.emplace(make_pair(j, b), idx.size());
    if (fresh) {
      int v = add(b), w = add(c);
      T[v].eval.emplace_back(j, it->second + 1);
      T[w].eval.emplace_back(j, -it->second - 1);
    }
    return {it->second, s};
  }
  template <int N> void run(int row, Vec &z, const vector<Vec> &q) {
    array<Sparse<N>, 4> op;
    Mat x = element(row, 1), y = element(row, 2), d{};
    for (int i = 0; i < 9; i++)
      for (int j = 0; j < 9; j++)
        d[i][j] = mod(y[i][j] * (x[i][i] - x[j][j]));
    op[1].make(x);
    op[2].make(y);
    op[3].make(d);
    MatN<N> unit{};
    for (int j = 0; j < N; j++)
      unit[j][j] = 1;
    auto rec = [&](auto &&self, int i, const MatN<N> &V) -> void {
      for (auto [j, id] : T[i].eval) {
        if (N == 81 && id < 0)
          continue;
        int u = abs(id) - 1;
        const int *base = q[j].data() + (N == 81 ? 0 : offset[1]);
        long long val = 0;
        for (int a = 0; a < N; a++)
          for (int b = 0; b < N; b++)
            val += base[a * N + b] * V[a][b];
        z[u] = mod(z[u] + (id < 0 ? -val : val));
      }
      for (int j = 1; j <= 3; ++j)
        if (T[i].child[j]) {
          if (j == 1) {
            MatN<N> W;
            for (int a = 0; a < N; a++)
              for (int b = 0; b < N; b++)
                W[a][b] = mod(op[j].diag[a] * V[a][b]);
            self(self, T[i].child[j], W);
          } else {
            unsigned tmp[N][N];
            MatN<N> W;
            for (int a = 0; a < N; a++)
              for (int b = 0; b < N; b++)
                tmp[a][b] = op[j].diag[a] * V[a][b];
            for (auto [a, b, f] : op[j].off)
              for (int k = 0; k < N; k++)
                tmp[b][k] += f * V[a][k];
            for (int a = 0; a < N; a++)
              for (int b = 0; b < N; b++)
                W[a][b] = tmp[a][b] % prime;
            self(self, T[i].child[j], W);
          }
        }
    };
    rec(rec, 0, unit);
  }
};
struct Chan {
  string record;
  map<int, int> c;
  int eval(const Vec &w) const {
    long long z = 0;
    for (auto [j, v] : c)
      z += v * w[j];
    return mod(z);
  }
};
Chan candidate(int b, int left, const string &perm, Trie &t, bool metric) {
  int shift = metric ? 0 : 2;
  int r = b - shift - left;
  assert(0 <= r && 0 <= left && left <= 6 && 2 * r + left <= 11 - shift &&
         perm.size() == 11);
  auto order = perm;
  sort(order.begin(), order.end());
  assert(order == "0123456789a");
  Chan c;
  c.record = to_string(left) + "/" + perm;
  for (int mask = 0; mask < (1 << (b - shift)); mask++) {
    int j = __builtin_popcount(mask & ((1 << left) - 1)),
        s = __builtin_parity(mask) ? -1 : 1;
    int x[11];
    fill(x, x + 11, 1);
    for (int i = 0; i < shift; i++)
      x[i] = 3;
    for (int h = 0; h < left; h++)
      x[shift + h] = 2 - ((mask >> h) & 1);
    for (int h = 0; h < r; h++) {
      int v = (mask >> (h + left)) & 1;
      x[shift + left + 2 * h] = 1 + v;
      x[shift + 1 + left + 2 * h] = 2 - v;
    }
    U w = 0;
    for (char ch : perm)
      w = 8 * w + x[dig(ch)];
    auto [u, f] = t.mark(j, w);
    if (f)
      c.c[u] += s * f;
  }
  return c;
}

} // namespace exchange
