// Literal comparison with the full nine-slot bracket. No active-slot pruning.
int det_full(vector<Row> a) {
  Row p(a.size());
  iota(p.begin(), p.end(), 0);
  int out = 0;
  do {
    int n = parity(p);
    for (int j = 0; j < int(p.size()); j++)
      n = md(n * a[j][p[j]]);
    out += n;
  } while (next_permutation(p.begin(), p.end()));
  return md(out);
}
int scalar(const Eight &w, const Input &col) {
  int total = 0;
  for (auto &mono : col) {
    int v = mono.f;
    for (int j = 3; j < 8; j++)
      if (!(mono.terms[5] & (1 << j)))
        v = md(v * w[j].u[4]);
    for (int t = 5; t >= 0 && v; t--) {
      vector<Row> rows;
      for (int j = 0; j < 8; j++)
        if (mono.terms[t] & (1 << j)) {
          if (t == 5)
            rows.push_back({w[j].u[4], w[j].u[3], w[j].u[2]});
          else if (t == 4)
            rows.push_back({dot(w[j].p, w[0].u), dot(w[j].p, w[1].u),
                            dot(w[j].p, w[2].u)});
          else
            rows.emplace_back(w[j].p.begin(), w[j].p.end());
        }
      assert(rows.size() == (t < 4 ? 5U : 3U));
      v = md(v * det_full(rows));
    }
    total += v;
  }
  return md(total);
}
int literal(const Waves &w, const Row &x, const Row &key, const Input &col) {
  int out = 0;
  for (int i = 0; i < 9; i++)
    for (int j = i + 1; j < 9; j++) {
      Row labels{x[i] + x[j]};
      Eight f{};
      for (int k = 0; k < 9; k++)
        if (k != i && k != j) {
          f[labels.size()] = w[k];
          labels.push_back(x[k]);
        }
      for (int mask = 0; mask < 256; mask++)
        if (__builtin_popcount(mask) == 3) {
          Row order;
          for (int group : {1, 0}) {
            Row a;
            for (int s = 0; s < 8; s++)
              if (((mask >> s) & 1) == group)
                a.push_back(s);
            stable_sort(a.begin(), a.end(),
                        [&](int l, int r) { return labels[l] < labels[r]; });
            order.insert(order.end(), a.begin(), a.end());
          }
          bool ok = true;
          for (int t = 0; t < 8; t++)
            if (labels[order[t]] != key[t])
              ok = false;
          if (!ok)
            continue;
          for (int z = 1; z < 17; z++) {
            f[0].p = lin(w[j].p, w[i].p, 1, z);
            f[0].u = lin(w[i].u, w[j].u, -z * dot(w[i].p, w[j].u),
                         dot(w[j].p, w[i].u));
            assert(!dot(f[0].p, f[0].u));
            Eight ordered;
            for (int t = 0; t < 8; t++)
              ordered[t] = f[order[t]];
            out = md(out + sign(i + j) * parity(order) *
                               power(inv(z), x[i] + 1) * scalar(ordered, col));
          }
        }
    }
  return md(out * inv(16));
}
void cross_check(int n) {
  auto candidates = profiles();
  set<Row> used;
  for (int tries = 0; tries < 64 && used.size() < 8; tries++) {
    auto x = candidates.begin();
    advance(x, gen() % candidates.size());
    auto w = probe();
    vector<Byte> out(n);
    test(*x, w, out);
    for (const auto &[key, b] : data6) {
      if (used.count(key))
        continue;
      auto t = find_if(out.begin() + b.pos, out.begin() + b.pos + b.cols.size(),
                       [](int u) { return u != 0; });
      if (t == out.begin() + b.pos + b.cols.size())
        continue;
      int j = t - out.begin() - b.pos;
      assert(literal(w, *x, key, b.cols[j]) == *t);
      w[3].u = {w[3].p[1], md(-w[3].p[0]), 0, 0, 0};
      assert(!literal(w, *x, key, b.cols[j]));
      used.insert(key);
      break;
    }
  }
  assert(used.size() == 8);
  cerr << "six active: direct comparison " << used.size() << endl;
}
