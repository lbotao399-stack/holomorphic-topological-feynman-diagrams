// Back substitution and exact elimination on the remaining coordinates.
#pragma once
#include "../seven-transport/rank.hpp"
struct Residual {
  vector<vector<uint16_t>> pivots, expansion;
  vector<int32_t> col;
  int rank = 0, m;
  void build(const Sparse &a) {
    m = a.A.size() - a.rank;
    assert(m < 3400);
    pivots.resize(m);
    expansion.resize(a.A.size());
    col.resize(m);
    int j = 0;
    for (int i = int(a.A.size()) - 1; i >= 0; i--) {
      auto &v = expansion[i];
      if (a.A[i].empty()) {
        v.resize(m);
        v[j++] = 1;
        continue;
      }
      fill(col.begin(), col.end(), 0);
      bool nz = false;
      assert(a.A[i].size() <= 512);
      for (auto [x, k] : a.A[i])
        if (x != i) {
          assert(x > i);
          auto &w = expansion[x];
          if (w.empty())
            continue;
          nz = true;
          for (int u = 0; u < m; u++)
            col[u] += (P - k) * w[u];
        }
      if (nz &&
          any_of(col.begin(), col.end(), [](int t) { return t % P != 0; })) {
        v.resize(m);
        for (int u = 0; u < m; u++)
          v[u] = col[u] % P;
      }
    }
    assert(j == m);
  }
  // Skip rows that vanish on this particular remaining vector. Every
  // accepted row is still checked by elimination on the whole residual space.
  uint32_t seed = 1729;
  vector<int> values, vectorx;
  void witness(const Sparse &a) {
    values.resize(a.n);
    vectorx.resize(m);
    for (int i = m - 1; i >= 0; i--) {
      auto &v = pivots[i];
      int64_t h = 0;
      if (v.empty()) {
        seed = seed * 1664525u + 1013904223u;
        vectorx[i] = 1 + seed % (P - 1);
        continue;
      }
      for (int j = i + 1; j < m; j++)
        h += v[j] * vectorx[j];
      vectorx[i] = mod(-h);
    }
    int k = 0;
    for (int i = a.n - 1; i >= 0; i--) {
      auto &r = a.A[i];
      int64_t h = 0;
      if (r.empty()) {
        values[i] = vectorx[k++];
        continue;
      }
      for (auto [j, z] : r)
        if (j != i)
          h += z * values[j];
      values[i] = mod(-h);
    }
  }
  void push(const Sparse &a, const Row &r) {
    if (m == rank)
      return;
    int64_t g = 0;
    for (auto [i, z] : r)
      g += int64_t(z) * values[i];
    if (!mod(g))
      return;
    int old = rank;
    add(r);
    assert(rank > old);
    witness(a);
  }
  void add(const Row &r) {
    if (m == rank)
      return;
    fill(col.begin(), col.end(), 0);

    int step = 0;
    for (auto [i, n] : r) {
      auto &v = expansion[i];
      if (v.empty())
        continue;
      n = mod(n);
      if (++step == 1500) {
        for (auto &x : col)
          x %= P;
        step = 0;
      }
      for (int j = 0; j < m; j++)
        col[j] += n * v[j];
    }
    for (int j = 0; j < m; j++)
      col[j] = mod(col[j]);
    for (int i = 0; i < m; i++) {
      if (i == 1800)
        for (int j = i; j < m; j++)
          col[j] %= P;
      int z = col[i] % P;
      if (!z)
        continue;
      auto &v = pivots[i];
      if (v.empty()) {
        v.resize(m);
        rank++;
        for (int j = i; j < m; j++)
          v[j] = col[j] % P * inv[z] % P;
        return;
      }
      for (int j = i + 1; j < m; j++)
        col[j] += (P - z) * v[j];
    }
  }
};
