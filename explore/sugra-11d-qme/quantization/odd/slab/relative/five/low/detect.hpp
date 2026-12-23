// Degree five, one primary pairing. Keep distinguished excess at least
// four. The last five rows of the resulting slice are explicit functions
// on the original physical symbol after subtracting the incoming image.
void detect(Stream &closed) {
  assert(closed.h == 8 && closed.dist == 1 && closed.got == 129196);
  closed.K.merge();
  assert(closed.K.first == 0 && closed.K.rows() == 64 &&
         closed.K.layers.size() == 1);
  for (int h : {6, 7}) {
    gen.seed(20261223 + h);
    low = 4;
    high = 9;
    Dims a = dims(5, 1, false);
    int cols = 0, nrows = 0;
    map<Shape, int> pos;
    vector<Basis> base;
    Dims targets;
    for (auto &[g, n] : a) {
      if (g.h() == h) {
        pos[g] = cols;
        base.emplace_back(g);
        Basis &b = base.back();
        b.build(n);
        cols += b.cols.size();
        b.perms.clear();
        b.ids.clear();
        b.marked.clear();
      } else if (g.h() == h + 1) {
        nrows += n + 16;
        targets[g] = n + 16;
      }
    }
    gen.seed(6798 + h);
    int cursor = 0;
    Matrix B(nrows, cols + (h == 7 ? closed.K.rows() : 0));
    for (auto [g, n] : targets) {
      auto p = plans(g);
      for (int i = 0; i < n; i += TILE) {
        int len = min(n - i, TILE);
        vector<Waves> waves(len);
        for (auto &w : waves)
          w = sample(g);
        for (auto &b : base)
          if (p.count(b)) {
            Matrix val(b.cols.size(), len);
            diff(b, g, p.at(b), val, 0, 0, len, waves);
            int o = pos.at(b);
            for (int j = 0; j < val.rows(); j++)
              for (int k = 0; k < len; k++)
                B.a[cursor + i + k][j + o] = val.a[j][k];
          }
        if (h == 6)
          continue;
        Matrix eval(closed.K.rows(), len);
        for (auto &b : closed.bases)
          if (b.x == g.x) {
            Matrix val(b.cols.size(), len);
            for (int k = 0; k < len; k += W) {
              int l = min(len - k, W);
              int mult[W];
              fill(mult, mult + W, 1);
              for (int j = 0; j < l; j++)
                b.load(waves[k + j], j);
              b.eval(1, mult, val, 0, k, l);
            }
            add_product(eval, closed.K.layers.front().L, closed.start.at(b),
                        val, 0);
          }
        for (int j = 0; j < eval.rows(); j++)
          for (int k = 0; k < len; k++)
            B.a[cursor + i + k][cols + j] = eval.a[j][k];
      }
      cursor += n;
    }
    assert(cursor == nrows);
    if (h == 6) {
      int rank = B.rank().size();
      assert(rank == 1843);
      cout << "h 8 r 1 restricted incoming at seven " << rank << endl;
      continue;
    }
    Matrix incoming(nrows, cols);
    for (int i = 0; i < nrows; i++)
      copy_n(B.a[i].begin(), cols, incoming.a[i].begin());
    Row all;
    int combined = B.rank(nullptr, &all).size();
    assert(combined == 3786);
    Matrix small(all.size(), cols);
    for (size_t j = 0; j < all.size(); j++)
      copy_n(incoming.a[all[j]].begin(), cols, small.a[j].begin());
    Row piv;
    int rank = small.rank(nullptr, &piv).size();
    assert(rank == 3781);
    cout << "h 8 r 1 restricted incoming at eight " << rank << " with cycles "
         << combined << endl;
    Row norm, extra;
    for (int j = 0; j < combined; j++)
      (binary_search(piv.begin(), piv.end(), j) ? norm : extra)
          .push_back(all[j]);
    cout << "h 8 r 1 normalizing tests (inclusive)";
    for (int j = 0; j < rank;) {
      int i = j++;
      while (j < rank && norm[j] == norm[j - 1] + 1)
        j++;
      cout << " " << norm[i];
      if (j > i + 1)
        cout << "-" << norm[j - 1];
    }
    cout << endl << "h 8 r 1 remaining tests";
    for (int i : extra)
      cout << " " << i;
    cout << endl;
  }
}
