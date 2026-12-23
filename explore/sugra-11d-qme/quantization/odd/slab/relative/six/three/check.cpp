#include "stage.hpp"

int scalar_rank(Matrix x) {
  int r = 0;
  for (int j = 0; j < x.cols(); j++) {
    int i = r;
    while (i < x.rows() && !x.a[i][j])
      i++;
    if (i == x.rows())
      continue;
    swap(x.a[i], x.a[r]);
    int t = inv(x.a[r][j]);
    for (i = r + 1; i < x.rows(); i++) {
      int q = x.a[i][j] * t % P;
      for (int u = j; u < x.cols(); u++)
        x.a[i][u] = md(x.a[i][u] - q * x.a[r][u]);
    }
    r++;
  }
  return r;
}

void annihilates(const Matrix &A, const Matrix &K) {
  assert(A.n == K.n);
  for (const auto &row : A.a)
    for (const auto &k : K.a)
      assert(!md(inner_product(row.begin(), row.end(), k.begin(), 0)));
}
void fill_test(Matrix &A) {
  for (auto &row : A.a)
    for (int j = 0; j < A.n; j++)
      row[j] = j % 7 ? gen() % P : 0;
}
int solve_test(const Matrix &A, Matrix &K) {
  auto copyA = A;
  int r = copyA.rank(&K).size();
  assert(r == scalar_rank(A));
  annihilates(A, K);
  return r;
}

int main() {
  Matrix A(252, 508), B(308, 508), C(308, 280);
  fill_test(A);
  fill_test(B);
  fill_test(C);
  Matrix K(141, A.n), L(29, K.rows() + C.n);
  int a = solve_test(A, K);
  Matrix J(B.rows(), K.rows() + C.n);
  for (int i = 0; i < B.rows(); i++) {
    for (int j = 0; j < K.rows(); j++)
      J.a[i][j] =
          md(inner_product(B.a[i].begin(), B.a[i].end(), K.a[j].begin(), 0));
    copy(C.a[i].begin(), C.a[i].end(), J.a[i].begin() + K.rows());
  }
  int b = solve_test(J, L);
  auto propagated = propagate(K, L, C.n);
  Matrix all(A.rows() + B.rows(), A.n + C.n);
  for (int i = 0; i < A.rows(); i++)
    copy(A.a[i].begin(), A.a[i].end(), all.a[i].begin());
  for (int i = 0; i < B.rows(); i++) {
    auto &row = all.a[A.rows() + i];
    copy(B.a[i].begin(), B.a[i].end(), row.begin());
    copy(C.a[i].begin(), C.a[i].end(), row.begin() + A.n);
  }
  annihilates(all, propagated);
  assert(a + b <= scalar_rank(all));
}
