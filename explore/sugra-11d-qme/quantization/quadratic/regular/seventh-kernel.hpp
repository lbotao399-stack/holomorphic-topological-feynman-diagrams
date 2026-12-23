struct Kernel {
  int m, surviving;
  V original, labels, pivot;
  vector<Tiny> basis;
  Kernel(Wide const &matrix, int n, int rows, V ranks)
      : m(n), original(ranks), pivot(m, -1), basis(m) {
    ck(m == int(ranks.size()) && int(matrix.size()) == n * rows && n < 3000);
    int r = 0;
    for (int i = 0; i < rows; i++) {
      Wide z(matrix.begin() + m * i, matrix.begin() + m * (i + 1));
      for (int j = m - 1; j >= 0; j--) {
        int c = z[j] % P;
        if (!c)
          continue;
        if (pivot[j] >= 0) {
          for (int k = 0; k < j; k++)
            z[k] += (P - c) * basis[j][k];
          continue;
        }
        pivot[j] = r++;
        basis[j].resize(j);
        int t = inv(c);
        for (int k = 0; k < j; k++)
          basis[j][k] = z[k] % P * t % P;
        break;
      }
    }
    surviving = m - r;
    for (int j = 0; j < m; j++) {
      if (pivot[j] < 0) {
        basis[j].resize(surviving);
        basis[j][labels.size()] = 1;
        labels.push_back(ranks[j]);
      } else {
        Wide tmp(surviving);
        for (int k = 0; k < j; k++)
          if (basis[j][k])
            for (int h = 0; h < surviving; h++)
              tmp[h] += (P - basis[j][k]) * basis[k][h];
        basis[j].resize(surviving);
        for (int h = 0; h < surviving; h++)
          basis[j][h] = tmp[h] % P;
      }
    }
    ck(int(labels.size()) == surviving);
    for (int i = 0; i < rows; i++) {
      Wide tmp(surviving);
      for (int j = 0; j < m; j++)
        if (int v = matrix[m * i + j])
          for (int h = 0; h < surviving; h++)
            tmp[h] += v * basis[j][h];
      for (auto t : tmp)
        ck(t % P == 0);
    }
  }
};
