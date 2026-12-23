#pragma once
#include "null.hpp"
void add_product(Matrix &out, const Matrix &left, int off, const Matrix &right,
                 int dest) {
  int m = left.rows(), n = right.n, u = right.rows();
  assert(out.rows() == m && out.n >= dest + n && left.n >= off + u);
  constexpr int chunk = 4096;
  static_assert(chunk * (P - 1) * (P - 1) < (1 << 24));
  for (int j0 = 0; j0 < n; j0 += 768) {
    int count = min(n - j0, 768);
    vector<float> block(m * count);
    for (int t = 0; t < u; t += chunk) {
      int z = min(chunk, u - t);
      vector<float> A(m * z), B(z * count);
      for (int i = 0; i < m; i++)
        for (int j = 0; j < z; j++)
          A[i * z + j] = left.a[i][off + t + j];
      for (int i = 0; i < z; i++)
        for (int j = 0; j < count; j++)
          B[i * count + j] = right.a[i + t][j0 + j];
      cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, count, z, 1,
                  A.data(), z, B.data(), count, 0, block.data(), count);
      for (int i = 0; i < m; i++)
        for (int j = 0; j < count; j++) {
          auto &v = out.a[i][dest + j0 + j];
          v = md(v + int(block[i * count + j]));
        }
    }
  }
}
Matrix propagate(const Matrix &old, const Matrix &next, int fresh) {
  if (!next.rows())
    return Matrix(0, 0);
  assert(next.n == old.rows() + fresh);
  Matrix out(next.rows(), old.n + fresh);
  if (old.rows())
    add_product(out, next, 0, old, 0);
  for (int i = 0; i < out.rows(); i++)
    copy(next.a[i].begin() + old.rows(), next.a[i].end(),
         out.a[i].begin() + old.n);
  return out;
}
struct Layer {
  int begin, prev;
  Matrix L;
  int end() const { return begin + L.n - prev; }
};
struct History {
  vector<Layer> layers;
  int first = 0;
  void clear(int at) {
    first = at;
    layers.clear();
  }
  int rows() const { return layers.empty() ? 0 : layers.back().L.rows(); }
  void merge() {
    if (layers.size() <= 1)
      return;
    int end = layers.back().end(), m = rows();
    Matrix out(m, end - first);
    auto top = std::move(layers.back());
    layers.pop_back();
    while (true) {
      for (int i = 0; i < m; i++)
        copy(top.L.a[i].begin() + top.prev, top.L.a[i].end(),
             out.a[i].begin() + (top.begin - first));
      if (layers.empty())
        break;
      auto &left = layers.back();
      assert(top.prev == left.L.rows() && top.begin == left.end());
      Matrix product(m, left.L.n);
      add_product(product, top.L, 0, left.L, 0);
      top = {left.begin, left.prev, std::move(product)};
      layers.pop_back();
    }
    assert(!top.prev && top.begin == first);
    layers.push_back({first, 0, std::move(out)});
  }
  void append(int begin, Matrix next) {
    int depth = rows();
    assert(begin == (layers.empty() ? first : layers.back().end()));
    layers.push_back({begin, depth, std::move(next)});
    if (size_t(rows()) * (layers.back().end() - first) <= 35000000)
      merge();
  }
};
