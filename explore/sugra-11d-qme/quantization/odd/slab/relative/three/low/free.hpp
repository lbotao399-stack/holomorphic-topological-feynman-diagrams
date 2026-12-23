#pragma once
// The first base-rank free coordinates are precisely the free coordinates of
// the old test. Generate their same combinations in column-major draw order.
void take_free_rows(const Matrix &joint, Matrix &next, int base, int rank,
                    int debt, int margin) {
  const int available = base - rank;
  const int take = debt > rank ? min(available, debt - rank + margin) : 0;
  assert(available >= 0 && available <= joint.rows());
  next = Matrix(take, base);
  if (!take)
    return;
  for (int i = 0; i < available; i++)
    for (int j = base; j < joint.n; j++)
      assert(!joint.a[i][j]);
  if (take == available) {
    for (int i = 0; i < take; i++)
      copy_n(joint.a[i].begin(), base, next.a[i].begin());
    return;
  }
  Matrix weights(take, available);
  for (int j = 0; j < available; j++)
    for (int i = 0; i < take; i++)
      weights.a[i][j] = gen() % P;
  Matrix original(0, base);
  for (int i = 0; i < available; i++)
    original.a.push_back(joint.a[i].first(base));
  add_product(next, weights, 0, original, 0);
}
