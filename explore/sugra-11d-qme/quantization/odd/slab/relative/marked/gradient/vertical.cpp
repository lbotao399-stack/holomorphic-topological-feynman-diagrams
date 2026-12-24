#define SCALARJET
#include "../bracket/archive.hpp"
struct Sectors {
  int h, dim = 0;
  vector<Basis> bases;
  map<Shape, int> start;
  Sectors(int h) : h(h) {
    gen.seed(128409311);
    for (auto &[g, n] : dims(0))
      if (g.h() == h) {
        auto &b = bases.emplace_back(g);
        // Two horizontal polarizations and the test vector span the
        // three-vector wedge. Its determinant on the ordinary pair is D_2.
        // All slots here are ordinary and the remaining factor is D_3.
        auto perms = std::move(b.actions.front());
        b.forms.clear();
        b.actions.clear();
        for (int i = 0; i < h; i++)
          for (int j = i + 1; j < h; j++) {
            WedgePattern pattern;
            pattern.pairs.emplace_back(i, j);
            for (int k = 0; k < h; k++)
              if (k != i && k != j)
                pattern.free.push_back(k);
            b.forms.push_back(pattern);
            b.actions.push_back(perms);
          }
        b.build(n, n + n / 8 + 96);
        assert(int(b.cols.size()) == n);
        start[g] = dim;
        dim += n;
      }
  }
};
void evaluate_ordered(Basis &b, Matrix &out, int offset, vector<Waves> &w,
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
// Express each boundary in the target basis by full rank interpolation.
// A complete target basis follows from the independent four-index count.
Matrix incoming(Sectors &a, Sectors &b) {
  Matrix M(a.dim, b.dim);
  for (auto &base : b.bases) {
    int n = base.cols.size(), count = n + 32;
    int pad = (n + 159) / 160 * 160;
    Matrix V(count, pad + a.dim);
    vector<Waves> w(count);
    for (auto &v : w)
      v = sample(base);
    Matrix L(n, count);
    Row take(9);
    iota(take.begin(), take.end(), 0);
    evaluate_ordered(base, L, 0, w, take, 1);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < count; j++)
        V.a[j][i] = L.a[i][j];
    auto terms = plans(base);
    for (auto &c : a.bases)
      if (terms.count(c)) {
        Matrix T(c.cols.size(), count);
        diff(c, terms.at(c), T, w);
        int offset = pad + a.start.at(c);
        for (int i = 0; i < T.rows(); i++)
          for (int j = 0; j < count; j++)
            V.a[j][offset + i] = T.a[i][j];
      }
    Matrix solutions(0, 0);
    auto piv = V.rank(&solutions);
    assert(int(piv.size()) == n && *max_element(piv.begin(), piv.end()) < n);
    for (int i = 0; i < a.dim; i++) {
      auto &row = solutions.a[pad - n + i];
      for (int j = 0; j < a.dim; j++)
        assert(row[pad + j] == (i == j));
      for (int j = 0; j < n; j++)
        M.a[i][b.start.at(base) + j] = md(-int(row[j]));
    }
    cerr << base << " " << n << " " << timer() << endl;
  }
  return M;
}

void evaluate(Basis &c, const Shape &t, int low, Matrix &V, int offset,
              vector<Waves> &samples) {
  assert(t.h() == c.h() && t.n() == 8);
  Row perm = t.x;
  do {
    Row take(c.h());
    iota(take.begin(), take.end(), 0);
    stable_sort(take.begin(), take.begin() + 8,
                [&](int i, int j) { return perm[i] < perm[j]; });
    evaluate_ordered(c, V, offset, samples, take, parity(take));
  } while (next_permutation(perm.begin() + low, perm.begin() + 8));
}
void append(Matrix &T, Matrix &M, int offset, int row = 0) {
  assert(offset + M.rows() <= T.n && M.n + row <= T.rows());
  for (int i = 0; i < M.rows(); i++)
    for (int j = 0; j < M.n; j++)
      T.a[row + j][offset + i] = M.a[i][j];
}
int main(int argc, char **argv) {
  assert(argc == 3);
  Archive a;
  a.read(argv[1]);
  ifstream f(argv[2]);
  int m, d;
  f >> m >> d;
  assert(d == a.K.rows() && m == 83 && d == 170 && a.K.n == 30672);
  Matrix P(m, d);
  for (auto &row : P.a)
    for (auto &v : row) {
      int x;
      f >> x;
      v = x;
      assert(x >= 0 && x < 17);
    }
  assert(f.good());
  Matrix S(m, a.K.n);
  add_product(S, P, 0, a.K, 0);
  Sectors D(6), A(7), B(8);
  assert(A.dim == 2935 && B.dim == 11312);
  // A fusion creates at most two excess-one slots. The displayed
  // three-soft coefficient sees only sources with at least one such slot.
  {
    auto N = incoming(D, A);
    int total = 0;
    for (auto &c : A.bases)
      if (c.x[0] == 1)
        total += c.cols.size();
    Matrix projected(D.dim, total);
    int j = 0;
    for (auto &c : A.bases)
      if (c.x[0] == 1) {
        for (int i = 0; i < D.dim; i++)
          copy_n(N.a[i].begin() + A.start.at(c), c.cols.size(),
                 projected.a[i].begin() + j);
        j += c.cols.size();
      }
    auto rank = projected.rank().size();
    assert(j == 2851 && rank == 271);
    cout << "vertical " << A.dim << " " << B.dim << " projected " << j
         << " rank " << rank << endl;
  }
  gen.seed(987654);
  auto M = incoming(A, B);
  int low = 3, n = 2656;
  vector<Waves> w(n);
  for (auto &v : w) {
    do {
      v = sample(B.bases.front());
      for (int j = 0; j < 5; j++) {
        int sum = 0;
        for (int i = low; i < 8; i++)
          sum += v[i][j];
        v[8][j] = md(-sum);
      }
    } while (!v[8][0] && !v[8][1]);
  }
  int pad = (A.dim + 159) / 160 * 160;
  Matrix T(n, pad + m);
  {
    Matrix V(B.dim, n), E(A.dim, n);
    for (auto &b : B.bases)
      if (!low || b.x[low - 1] == 1) {
        evaluate(b, b, low, V, B.start.at(b), w);
        cerr << "boundary " << b << " " << timer() << endl;
      }
    add_product(E, M, 0, V, 0);
    append(T, E, 0);
  }
  {
    // For each scalar descriptor move the vertical role through its
    // wedge, then alternate the five unscaled horizontal arguments.
    Matrix E(m, n);
    for (auto &src : a.bases) {
      Matrix V(src.desc.size(), n);
      Row u = src.whole();
      int last = 0;
      for (int j = 0; j < 9; j++) {
        if (u[j] == last)
          continue;
        last = u[j];
        Shape t = src;
        t.x = u;
        t.x.erase(t.x.begin() + j);
        t.x.push_back(last);
        if ((low && t.x[low - 1] > 1) || !possible(src, t))
          continue;
        Basis c(static_cast<const Shape &>(src));
        bool matched = false;
        vector<vector<Perm>> moves;
        for (auto &form : src.forms) {
          moves.push_back(form.perms(src, t));
          matched |= !moves.back().empty();
        }
        if (!matched)
          continue;
        for (auto &d : src.desc)
          c.cols.push_back(c.expand(d, moves[d.pat]));
        evaluate(c, t, low, V, 0, w);
      }
      add_product(E, S, a.start.at(src), V, 0);
      cerr << "scalar " << src << " " << timer() << endl;
    }
    append(T, E, pad);
  }
  auto p = T.rank();
  int plus = count_if(p.begin(), p.end(), [&](int j) { return j >= pad; });
  assert(p.size() == 2583 && plus == 3);
  cout << "low " << low << " rows " << n << " boundary " << p.size() - plus
       << " extra " << plus << endl;
}
