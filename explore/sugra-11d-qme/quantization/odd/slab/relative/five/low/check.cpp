#include "stage.hpp"

int scalar_rank(const Matrix &x0) {
  Matrix x(x0.rows(), x0.n);
  for (int i = 0; i < x.rows(); i++)
    copy(x0.a[i].begin(), x0.a[i].end(), x.a[i].begin());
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
  Matrix copyA(A.rows(), A.n);
  for (int i = 0; i < A.rows(); i++)
    copy(A.a[i].begin(), A.a[i].end(), copyA.a[i].begin());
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
  for (auto [m, n] :
       vector<pair<int, int>>{{521, 273}, {151, 396}, {236, 701}}) {
    Matrix E(m, n), J(m, n);
    fill_test(E);
    for (int i = 0; i < m; i++)
      copy(E.a[i].begin(), E.a[i].end(), J.a[i].begin());
    Row pivots;
    Matrix N(0, 0);
    auto rank = J.rank(&N, &pivots);
    assert(int(rank.size()) == scalar_rank(E));
    annihilates(E, N);
    Matrix F(pivots.size(), n);
    for (int i = 0; i < int(pivots.size()); i++)
      copy(E.a[pivots[i]].begin(), E.a[pivots[i]].end(), F.a[i].begin());
    assert(scalar_rank(F) == int(rank.size()));
  }
  History chain;
  chain.clear(1000);
  Matrix dense(0, 0);
  for (auto [fresh, keep] :
       vector<pair<int, int>>{{236, 94}, {76, 105}, {180, 59}, {35, 72}}) {
    Matrix R(keep, dense.rows() + fresh);
    fill_test(R);
    auto next = propagate(dense, R, fresh);
    chain.layers.push_back({1000 + dense.n, dense.rows(), std::move(R)});
    dense = std::move(next);
  }
  Matrix Y(dense.n, 83), D(dense.rows(), 83);
  fill_test(Y);
  add_product(D, dense, 0, Y, 0);
  Matrix result(0, 83);
  for (auto &layer : chain.layers) {
    Matrix partial(layer.L.rows(), 83);
    if (layer.prev)
      add_product(partial, layer.L, 0, result, 0);
    Matrix B(layer.end() - layer.begin, 83);
    for (int i = 0; i < B.rows(); i++)
      copy(Y.a[layer.begin + i - 1000].begin(),
           Y.a[layer.begin + i - 1000].end(), B.a[i].begin());
    add_product(partial, layer.L, layer.prev, B, 0);
    result = std::move(partial);
  }
  assert(D.store == result.store);
  chain.merge();
  assert(chain.layers.size() == 1 &&
         dense.store == chain.layers.front().L.store);
}
