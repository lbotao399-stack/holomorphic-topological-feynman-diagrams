void build(int dim, int count = 0) {
  if (!count)
    count = dim + dim / 8 + 80;
  vector<Waves> probes(count);
  for (auto &w : probes)
    w = sample(*this);
  Matrix K(0, 0);
  vector<Column> chosen;
  vector<Descriptor> data;
  int rounds = 0, stalled = 0;
  while (int(chosen.size()) < dim && rounds < 60 && stalled < 16) {
    int need = dim - int(chosen.size());
    int ask = rounds ? max({40, 2 * need, dim / 40}) : dim * 11 / 10 + 12;
    if (stalled >= 2)
      ask = max(ask, dim / 4 + 80);
    if (stalled >= 6)
      ask = max(ask, dim / 2 + 160);
    for (int tries = 0; int(cols.size()) < ask && tries < 25 * ask; tries++)
      generate();
    int num = cols.size();
    if (!num)
      break;
    Matrix values(num, count);
    int mult[W];
    fill(mult, mult + W, 1);
    for (int l = 0; l < count; l += W) {
      int len = min(W, count - l);
      for (int j = 0; j < len; j++)
        load(probes[l + j], j);
      eval(1, mult, values, 0, l, len);
    }
    Row idx;
    if (!rounds)
      values.rank(&K, &idx);
    else {
      Matrix V(num, K.rows()), KT(count, K.rows());
      for (int i = 0; i < K.rows(); i++)
        for (int j = 0; j < count; j++)
          KT.a[j][i] = K.a[i][j];
      add_product(V, values, 0, KT, 0);
      Matrix L(0, 0);
      V.rank(&L, &idx);
      Matrix next(L.rows(), count);
      add_product(next, L, 0, K, 0);
      K = std::move(next);
    }
    for (int i : idx) {
      chosen.push_back(std::move(cols[i]));
      data.push_back(desc[i]);
    }
    cols.clear();
    desc.clear();
    if (int(chosen.size()) > dim) {
      cerr << "overflow " << *this << " " << chosen.size() << "/" << dim
           << endl;
      break;
    }
    if (idx.empty())
      stalled++;
    else
      stalled = 0;
    rounds++;
  }
  if (int(chosen.size()) != dim)
    cerr << "partial " << *this << " " << chosen.size() << "/" << dim << endl;
  cols.swap(chosen);
  desc.swap(data);
  ids.clear();
  marked.clear();
  actions.clear();
}
