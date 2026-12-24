#pragma once
#ifdef __APPLE__
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#else
#include <cblas.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <span>
using namespace std;
static constexpr int P = 17, W = 32;
inline int md(int v) {
  v %= P;
  return v < 0 ? v + P : v;
}
inline int inv(int a) {
  int s = 1;
  for (int i = P - 2; i; i >>= 1, a = md(a * a))
    if (i & 1)
      s = md(s * a);
  assert(a);
  return s;
}
using Row = vector<int>;
using Byte = uint8_t;
mt19937 gen(128409311);
const auto start = chrono::steady_clock::now();
double timer() {
  return chrono::duration<double>(chrono::steady_clock::now() - start).count();
}
struct Matrix {
  int n;
  vector<Byte> store;
  vector<span<Byte>> a;
  Matrix(int r, int c) : n(c), store(size_t(r) * c), a(r) {
    for (int i = 0; i < r; i++)
      a[i] = span<Byte>(store.data() + size_t(i) * n, n);
  }
  Matrix(const Matrix &) = delete;
  Matrix &operator=(const Matrix &) = delete;
  Matrix(Matrix &&) = default;
  Matrix &operator=(Matrix &&) = default;
  int rows() const { return int(a.size()); }
  int cols() const { return n; }
  Row rank(Matrix *kernel = nullptr, Row *chosen = nullptr, int budget = -1,
           int margin = 12, bool keep_spare = false) {
    struct Panel {
      int m, first;
      Row piv;
      vector<float> basis;
    };
    vector<Panel> panels;
    Row result;
    int m = rows(), n = cols();
    assert(0 <= m && m <= 60000 && 0 <= n && n <= 60000);
    constexpr int L = 160;
    static_assert(L * (P - 1) * (P - 1) < (1 << 24));
    // Compute a normalized panel of independent rows, then eliminate
    // against the entire trailing matrix in batches. Dropped rows are free.
    for (int first = 0; first < n && m; first += L) {
      int last = min(n, first + L), w = last - first;
      Row perm(w, -1), piv;
      vector<array<int, 2 * L>> b(w + 1);
      int r = 0;
      for (int i = 0; i < m && r < w; i++) {
        auto &v = b[r];
        fill(v.begin(), v.begin() + 2 * w, 0);
        v[w + r] = 1;
        for (int j = 0; j < w; j++)
          v[j] = a[i][first + j];
        for (int x = 0; x < r; x++) {
          auto &u = b[x];
          int f = md(v[piv[x] - first]);
          if (f)
            for (int k = 0; k < 2 * w; k++)
              v[k] -= f * u[k];
        }
        for (int j = 0; j < w; j++) {
          int f = md(v[j]);
          if (!f)
            continue;
          if (perm[j] == -1) {
            perm[j] = r;
            piv.push_back(first + j);
            int t = inv(f);
            for (int k = 0; k < 2 * w; k++)
              v[k] = md(md(v[k]) * t);
            for (int ll = 0; ll < r; ll++) {
              auto &u = b[ll];
              int f = u[j];
              if (!f)
                continue;
              for (int k = 0; k < 2 * w; k++)
                u[k] = md(u[k] - f * v[k]);
            }
            swap(a[i], a[r]);
            r++;
            break;
          }
          assert(false);
        }
      }
      if (!r)
        continue;
      result.insert(result.end(), piv.begin(), piv.end());
      if (kernel) {
        vector<float> b0(r * r);
        for (int i = 0; i < r; i++)
          for (int j = 0; j < r; j++)
            b0[i * r + j] = b[i][w + j];
        panels.push_back({m, first, piv, std::move(b0)});
      }
      if (last < n && m > r) {
        int u = m - r;
        vector<float> basis(r * r), panel(u * r);
        for (int i = 0; i < r; i++)
          for (int j = 0; j < r; j++)
            basis[i * r + j] = b[i][w + j];
        for (int i = 0; i < u; i++)
          for (int j = 0; j < r; j++)
            panel[i * r + j] = a[i + r][piv[j]];
        for (int edge = last; edge < n; edge += 448) {
          int t = min(448, n - edge);
          vector<float> right(r * t), mult(r * t), prod(u * t);
          for (int i = 0; i < r; i++)
            for (int j = 0; j < t; j++)
              right[i * t + j] = a[i][edge + j];
          cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, r, t, r, 1,
                      basis.data(), r, right.data(), t, 0, mult.data(), t);
          for (auto &x : mult)
            x = int(x) % P;
          cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, u, t, r, 1,
                      panel.data(), r, mult.data(), t, 0, prod.data(), t);
          for (int i = 0; i < u; i++)
            for (int j = 0; j < t; j++)
              a[i + r][edge + j] =
                  md(a[i + r][edge + j] - int(prod[i * t + j]));
        }
      }
      rotate(a.begin(), a.begin() + r, a.begin() + m);
      m -= r;
    }
    if (chosen) {
      for (int i = m; i < rows(); i++) {
        auto idx = (a[i].data() - store.data()) / n;
        assert(0 <= idx && idx < rows());
        chosen->push_back(idx);
      }
      sort(chosen->begin(), chosen->end());
      assert(chosen->size() == result.size());
    }
    if (kernel) {
      if (budget >= 0) {
        int need = budget - int(result.size());
        if (need <= 0 && !keep_spare) {
          *kernel = Matrix(0, n);
          return result;
        }
        *kernel = Matrix(min(n - int(result.size()), max(0, need) + margin), n);
      }
      if (!kernel->n)
        *kernel = Matrix(n - int(result.size()), n);
      kernel->a.resize(min(kernel->rows(), n - int(result.size())));
      int N = kernel->rows();
      assert(kernel->n == n && n <= 60000);
      vector<bool> isp(n);
      for (int i : result)
        isp[i] = true;
      if (N == n - int(result.size())) {
        int cur = 0;
        for (int i = 0; i < n; i++)
          if (!isp[i])
            kernel->a[cur++][i] = 1;
        assert(cur == N);
      } else
        for (int i = 0; i < n; i++)
          if (!isp[i])
            for (int j = 0; j < N; j++)
              kernel->a[j][i] = gen() % P;
      for (int at = 0; at < N; at += 128) {
        int K = min(128, N - at);
        vector<float> coeff(K * n);
        for (int i = 0; i < n; i++)
          for (int j = 0; j < K; j++)
            coeff[i * K + j] = kernel->a[at + j][i];
        for (auto it = panels.rbegin(); it != panels.rend(); it++) {
          int r = (int)it->piv.size(), t = n - it->first;
          vector<float> mat(r * t), target(r * K), out(r * K);
          for (int i = 0; i < r; i++)
            for (int j = 0; j < t; j++)
              mat[i * t + j] = a[it->m - r + i][it->first + j];
          cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, r, K, t, 1,
                      mat.data(), t, coeff.data() + it->first * K, K, 0,
                      target.data(), K);
          for (auto &x : target)
            x = int(x) % P;
          cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, r, K, r, 1,
                      it->basis.data(), r, target.data(), K, 0, out.data(), K);
          for (int i = 0; i < r; i++)
            for (int j = 0; j < K; j++)
              coeff[it->piv[i] * K + j] = md(-int(out[i * K + j]));
        }
        for (int i = 0; i < n; i++)
          for (int j = 0; j < K; j++)
            kernel->a[at + j][i] = int(coeff[i * K + j]);
      }
    }
    sort(result.begin(), result.end());
    return result;
  }
};
