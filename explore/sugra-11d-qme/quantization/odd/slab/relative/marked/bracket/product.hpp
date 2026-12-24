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
