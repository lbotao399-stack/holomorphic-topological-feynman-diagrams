// Appended to the ranker through its Schur update.
// Keep the inverse diagonal blocks to recover the kernel.
struct Step {
  int start, k;
};
void kernel(Mat &M) {
  const int s = 128;
  vector<int> order;
  vector<Step> steps;
  for (int j = 0; j < M.m; j++)
    order.push_back(j);
  int rank = 0, end = M.m;
  while (rank < M.n && rank < end) {
    // Pivot on a panel. Move its free columns to the right of the active part.
    int w = min(s, end - rank);
    Mat B(M.n - rank, w);
    for (int i = 0; i < B.n; i++)
      copy_n(M[i + rank] + rank, w, B[i]);
    int k = 0;
    vector<int> piv;
    for (int c = 0; c < w; c++) {
      int i = k;
      while (i < B.n && !B[i][c])
        i++;
      if (i == B.n)
        continue;
      if (i != k) {
        swap_ranges(B[i], B[i] + w, B[k]);
        swap_ranges(M[rank + i] + rank, M[rank + i] + M.m, M[rank + k] + rank);
      }
      piv.push_back(c);
      auto d = inv[B[k][c]];
      for (int l = k + 1; l < B.n; l++)
        if (B[l][c])
          add(B[l] + c, B[k] + c, w - c, P - B[l][c] * d % P);
      k++;
    }
    int last = end;
    vector<pair<int, int>> swaps;
    auto change = [&](int i, int j) {
      if (i != j) {
        swaps.emplace_back(i, j);
        swap(order[i], order[j]);
      }
    };
    for (int t = 0; t < k; t++)
      change(rank + t, rank + piv[t]);
    for (int t = k; t < w; t++) {
      end--;
      if (end >= rank + w)
        change(rank + t, end);
    }
    assert(last - end == w - k);
    if (!swaps.empty()) {
      for (int i = 0; i < M.n; i++)
        for (auto [h, l] : swaps)
          swap(M[i][h], M[i][l]);
    }
    if (!k)
      continue;
    Mat T(k, 2 * k);
    for (int i = 0; i < k; i++) {
      T[i][k + i] = 1;
      for (int t = 0; t < k; t++)
        T[i][t] = M[rank + i][rank + t];
    }
    for (int i = 0; i < k; i++) {
      assert(T[i][i]);
      int d = inv[T[i][i]];
      for (int l = i; l < 2 * k; l++)
        T[i][l] = T[i][l] * d % P;
      for (int t = 0; t < k; t++)
        if (t != i && T[t][i])
          add(T[t] + i, T[i] + i, 2 * k - i, P - T[t][i]);
    }
    Mat L(B.n - k, k);
    for (int a = 0; a < L.n; a++)
      for (int t = 0; t < k; t++)
        add(L[a], T[t] + k, k, M[rank + k + a][rank + t]);
    schur(M, rank, rank + k, L, k);
    for (int i = 0; i < k; i++)
      copy_n(T[i] + k, k, M[rank + i] + rank);
    steps.push_back({rank, k});
    rank += k;
  }
  // Solve from the bottom block with unit vectors on the free columns.
  int nullity = M.m - rank;
  Mat Z(M.m, nullity);
  for (int i = 0; i < nullity; i++)
    Z[rank + i][i] = 1;
  while (!steps.empty()) {
    auto [r, k] = steps.back();
    steps.pop_back();
    Mat Y(k, nullity);
    for (int i = 0; i < k; i++)
      for (int j = r + k; j < M.m; j++)
        if (M[r + i][j])
          add(Y[i], Z[j], nullity, P - M[r + i][j]);
    for (int i = 0; i < k; i++)
      for (int j = 0; j < k; j++)
        if (M[r + i][r + j])
          add(Z[r + i], Y[j], nullity, M[r + i][r + j]);
  }
  printf("%d\n", nullity);
  fwrite(order.data(), sizeof(int), order.size(), stdout);
  for (int i = 0; i < M.m; i++)
    fwrite(Z[i], 1, nullity, stdout);
}
int main() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1)
        inv[i] = j;
  int n, m;
  assert(scanf("%d %d", &n, &m) == 2 && getchar() == '\n');
  Mat M(n, m);
  for (int i = 0; i < n; i++)
    assert(fread(M[i], 1, m, stdin) == size_t(m));
  kernel(M);
}
