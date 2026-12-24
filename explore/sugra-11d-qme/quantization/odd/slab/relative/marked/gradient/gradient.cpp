#include "maps.hpp"
struct Sectors {
  int dim = 0;
  vector<Basis> bases;
  map<Shape, int> start;
  Sectors(int h) {
    gen.seed(128409311);
    for (auto &[g, n] : dims(0))
      if (g.h() == h) {
        auto &b = bases.emplace_back(g);
        b.build(n, n + n / 8 + 96);
        assert(int(b.cols.size()) == n);
        start[g] = dim;
        dim += n;
      }
  }
};

#ifdef SCALARJET
void literal(Basis &b, Matrix &out, int offset, vector<Waves> &w,
             const Row &take, int sign) {
  int mult[W];
  fill(mult, mult + W, 1);
  for (int at = 0; at < int(w.size()); at += W) {
    int m = min(W, int(w.size()) - at);
    for (int j = 0; j < m; j++) {
      Waves v;
      for (int i = 0; i < b.h(); i++)
        v[i] = w[at + j][take[i]];
      b.load(v, j);
    }
    b.eval(sign, mult, out, offset, at, m);
  }
}
struct Trial {
  int number, sg;
  Descriptor d;
};
using Families = map<Shape, vector<Trial>>;
// Replace one occurrence of momentum slot by the total momentum.
// Terms with a repeated determinant row or a self-pairing are zero.
void spread(Families &all, int number, const Shape &b, const Descriptor &src,
            int slot, int where) {
  assert(b.h() == 8 && b.x[slot] > 1);
  for (int other = 0; other < 8; other++) {
    Descriptor d = src;
    int sg = 1;
    if (where < 3) {
      int mask = d.masks[where];
      assert(mask >> slot & 1);
      mask ^= 1 << slot;
      if (mask >> other & 1)
        continue;
      sg *= sign(__builtin_popcount(mask >> slot) +
                 __builtin_popcount(mask >> other));
      d.masks[where] = mask | (1 << other);
    } else {
      if (other == where - 3)
        continue;
      assert(d.pairs[where - 3] == slot);
      d.pairs[where - 3] = other;
    }
    Shape g = b;
    g.x[slot]--;
    g.x[other]++;
    Row order(8);
    iota(order.begin(), order.end(), 0);
    stable_sort(order.begin(), order.end(),
                [&](int i, int j) { return g.x[i] < g.x[j]; });
    sort(g.x.begin(), g.x.end());
    Row map(8);
    for (int i = 0; i < 8; i++)
      map[order[i]] = i;
    sg *= parity(order);
    Descriptor sorted{};
    for (int j = 0; j < 3; j++) {
      int mask = d.masks[j], next = 0;
      for (int t = 0; t < 8; t++)
        if (mask >> t & 1) {
          sg *= sign(__builtin_popcount(next >> map[t]));
          next |= 1 << map[t];
        }
      sorted.masks[j] = next;
    }
    for (int i = 0; i < 8; i++)
      sorted.pairs[map[i]] = map[d.pairs[i]];
    all[g].push_back({number, sg, sorted});
  }
}
void upper(Sectors &a) {
  constexpr int tries = 3, ask = 160;

  gen.seed(794417);
  Families all;
  int num = 0;
  set<Shape> targets;
  int count = 0;
  for (auto &b : a.bases) {
    for (auto &[s, q] : plans(b))
      if (s.x.back() <= 10)
        targets.insert(s);
    count += b.cols.size() + 16;
    for (const auto &d : b.desc) {
      vector<pair<int, int>> op;
      for (int i = 0; i < 8; i++)
        if (b.x[i] > 1) {
          for (int k = 0; k < 3; k++)
            if (d.masks[k] >> i & 1)
              op.emplace_back(i, k);
          for (int k = 0; k < 8; k++)
            if (d.pairs[k] == i)
              op.emplace_back(i, k + 3);
        }
      assert(int(op.size()) >= tries);
      for (int t = 0; t < tries; t++) {
        int j = t + gen() % (op.size() - t);
        swap(op[t], op[j]);
        auto [i, k] = op[t];
        spread(all, num++, b, d, i, k);
      }
    }
  }
  vector<Basis> seven;
  map<Shape, int> start;
  int n = 0;
  for (auto &s : targets) {
    start[s] = n;
    auto &b = seven.emplace_back(s);
    for (int j = 0; j < 25 * ask && int(b.cols.size()) < ask; j++)
      b.generate();
    n += b.cols.size();
  }
  int pad = (num + 159) / 160 * 160;
  Matrix T(count, pad + n);
  int cur = 0;
  cerr << "divergence " << num << " seven " << n << " rows " << count << " "
       << timer() << endl;
  for (auto &base : a.bases) {
    auto &list = all[base];
    int width = base.cols.size() + 16;
    vector<Waves> w(width);
    for (auto &v : w)
      v = sample(base);
    Row take(8);
    iota(take.begin(), take.end(), 0);
    for (int at = 0; at < int(list.size()); at += 1024) {
      int len = min(1024, int(list.size()) - at);
      Basis c(static_cast<const Shape &>(base));
      c.cols.clear();
      for (int i = 0; i < len; i++) {
        auto &d = list[at + i].d;
        c.cols.push_back(c.expand(d, c.actions[0]));
      }
      Matrix V(len, width);
      literal(c, V, 0, w, take, 1);
      for (int i = 0; i < len; i++) {
        auto &x = list[at + i];
        for (int j = 0; j < width; j++) {
          auto &v = T.a[cur + j][x.number];
          v = md(v + x.sg * V.a[i][j]);
        }
      }
    }
    auto actions = plans(base);
    for (auto &b : seven)
      if (!b.cols.empty() && actions.count(b)) {
        int off = start.at(b);
        Matrix V(b.cols.size(), width);
        diff(b, actions.at(b), V, w);
        for (int i = 0; i < V.rows(); i++)
          for (int j = 0; j < width; j++)
            T.a[cur + j][pad + off + i] = V.a[i][j];
      }
    cur += width;
    cerr << "processed " << base << " " << cur << " " << timer() << endl;
  }
  auto piv = T.rank();
  int first = 0;
  for (int x : piv)
    first += x < pad;
  assert(first == 2347 && piv.size() == 2398);
  cout << "divergences " << first << " complement " << a.dim - first
       << " with boundaries " << piv.size() << " upper " << a.dim - piv.size()
       << endl;
}
// Extract degree three in each of the first three scaling parameters.
// The last momentum compensates the resulting total.
void balance(Sectors &b, Matrix &V) {
  constexpr int n = 576, low = 3;
  vector<Waves> samples(n);
  for (auto &w : samples) {
    w = sample(b.bases.front());
    for (int k = 0; k < 5; k++) {
      int sum = 0;
      for (int i = low; i < 8; i++)
        sum += w[i][k];
      w[8][k] = md(-sum);
    }
  }

  int assignments = 0;
  for (auto &c : b.bases) {
    if (low && c.x[low - 1] != 1)
      continue;
    Row perm = c.x;
    do {
      Row take(9);
      iota(take.begin(), take.end(), 0);
      stable_sort(take.begin(), take.end(),
                  [&](int i, int j) { return perm[i] < perm[j]; });
      literal(c, V, b.start.at(c), samples, take, parity(take));
      assignments++;
    } while (next_permutation(perm.begin() + low, perm.end()));
    cerr << "evaluated " << c << " assignments " << assignments << " "
         << timer() << endl;
  }
}

#endif
constexpr int currents = 11594, tests4 = 9515;
#ifdef SCALARJET
constexpr int scalars = 3223, tests5 = 2064, samples = 576;
#endif
// Reproduce the probes in sector 000, including the same width margin.
int count(int n) {
  constexpr int debt = MARK ? 8185 : 1486;
  constexpr int available = MARK ? 16619 : 2058;
  constexpr int limit = debt + 320 + debt / 12;
  return min(n + 12, int(double(n) * limit / available) + 24);
}
int main(int argc, char **argv) {
  assert(argc == 2);
#ifndef SCALARJET
  Sectors a(8);
  assert(a.dim == currents);
  ofstream f(argv[1], ios::binary);
  Matrix T(currents, tests4);
  int offset = 0;
  for (auto &[g, n] : dims(0))
    if (g.h() == 9) {
      int num = count(n);
      vector<Waves> w(num);
      for (auto &v : w)
        v = sample(g);
      f.write((const char *)g.x.data(), 9 * sizeof(int));
      f.write((const char *)&num, sizeof(num));
      f.write((const char *)w.data(), sizeof(Waves) * num);
      auto terms = plans(g);
      for (auto &c : a.bases)
        if (terms.count(c)) {
          Matrix M(c.cols.size(), num);
          diff(c, terms.at(c), M, w);
          for (int i = 0; i < M.rows(); i++)
            copy_n(M.a[i].begin(), num,
                   T.a[a.start.at(c) + i].begin() + offset);
        }
      offset += num;
      cerr << "four " << g << " " << offset << " " << timer() << endl;
    }
  assert(offset == tests4);
  f.write((const char *)T.store.data(), T.store.size());
  f.close();
  assert(f.good());
  auto rank = T.rank().size();
  assert(rank == 8180);
  cout << "four-index rows " << tests4 << " columns " << currents << " rank "
       << rank << endl;
#else
  Sectors a(8), b(9);
  assert(a.dim == 2629 && b.dim == scalars);
  // Pad between tests so no pivot panel meets two different tests.
  constexpr int start4 = (tests5 + 159) / 160 * 160;
  constexpr int startE = start4 + (tests4 + 159) / 160 * 160;
  Matrix T(currents + scalars, startE + samples);
  int offset = 0;
  for (auto &[g, n] : dims(0))
    if (g.h() == 10) {
      int num = count(n);
      vector<Waves> w(num);
      for (auto &v : w)
        v = sample(g);
      auto terms = plans(g);
      for (auto &c : b.bases)
        if (terms.count(c)) {
          Matrix M(c.cols.size(), num);
          diff(c, terms.at(c), M, w);
          for (int i = 0; i < M.rows(); i++)
            copy_n(M.a[i].begin(), num,
                   T.a[currents + b.start.at(c) + i].begin() + offset);
        }
      offset += num;
      cerr << "five " << g << " " << offset << " " << timer() << endl;
    }
  assert(offset == tests5);
  ifstream f(argv[1], ios::binary);
  offset = 0;
  while (offset < tests4) {
    Shape g{0, 0, 0, Row(9)};
    int num = 0;
    f.read((char *)g.x.data(), 9 * sizeof(int));
    f.read((char *)&num, sizeof(num));
    assert(f && num > 0 && num <= tests4 - offset);
    vector<Waves> w(num);
    f.read((char *)w.data(), sizeof(Waves) * num);
    assert(f);
    // The gradient raises one Taylor order. Restore the scalar profile
    // and its alternating sign before multiplying by the first momentum
    // component.
    for (int i = 0; i < 9; i++)
      if (g.x[i] > 1) {
        Shape t = g;
        t.x[i]--;
        Row take(9);
        iota(take.begin(), take.end(), 0);
        stable_sort(take.begin(), take.end(),
                    [&](int j, int k) { return t.x[j] < t.x[k]; });
        sort(t.x.begin(), t.x.end());
        auto it = find_if(b.bases.begin(), b.bases.end(),
                          [&](auto &c) { return c == t; });
        if (it == b.bases.end())
          continue;
        Matrix X(it->cols.size(), num);
        literal(*it, X, 0, w, take, parity(take));
        for (int j = 0; j < X.rows(); j++)
          for (int k = 0; k < num; k++) {
            auto &y = T.a[currents + b.start.at(t) + j][start4 + offset + k];
            y = md(y - X.a[j][k] * w[k][i][0]);
          }
      }
    offset += num;
    cerr << "gradient " << g << " " << offset << " " << timer() << endl;
  }
  for (int i = 0; i < currents; i++)
    f.read((char *)T.a[i].data() + start4, tests4);
  assert(f && f.peek() == EOF);
  upper(a);
  gen.seed(652710);
  Matrix E(b.dim, samples);
  balance(b, E);
  for (int i = 0; i < scalars; i++)
    copy_n(E.a[i].begin(), samples, T.a[currents + i].begin() + startE);
  auto piv = T.rank();
  int rank5 = 0, rank4 = 0, rankE = 0;
  for (int i : piv) {
    if (i < start4)
      rank5++;
    else if (i < startE)
      rank4++;
    else
      rankE++;
  }
  cout << "five-index rows " << tests5 << " columns " << scalars << " rank "
       << rank5 << endl;
  cout << "gradient and four-index " << rank4 << " balanced " << rankE
       << " joint " << piv.size() << endl;
  cout << "net scalar rank " << piv.size() - 8180 - 231 << " residual "
       << scalars - 1737 - (piv.size() - 8180 - 231) << endl;
  assert(rank5 == 1483 && rank4 == 8182 && rankE == 232 && piv.size() == 9897);
#endif
}
