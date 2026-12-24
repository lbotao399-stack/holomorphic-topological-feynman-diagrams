#include "lifted.hpp"
struct Test {
  Shape g;
  vector<Waves> w;
  int offset;
  Plans a;
  Test(const Shape &g, int n, int off, mt19937 &local)
      : g(g), w(n), offset(off), a(plans(g)) {
    swap(gen, local);
    for (auto &v : w)
      v = sample(g);
    swap(gen, local);
  }
};
// Store only the test profiles and sizes alongside the coefficient
// matrix. The separate seed regenerates every sampled wave in order.
struct Probe {
  int sec, width = 0;
  vector<Test> tests;
  mt19937 local{49320017};
  Matrix K{0, 0};
  Probe(int sec) : sec(sec) {}
  void add(const Shape &g, int n) {
    tests.emplace_back(g, n, width, local);
    width += n;
  }
  void write(string path) {
    ofstream f(path, ios::binary);
    assert(f.good());
    auto put = [&](int x) { f.write((char *)&x, sizeof(x)); };
    put(sec);
    put((int)tests.size());
    for (auto &t : tests) {
      for (auto i : t.g.x)
        put(i);
      put(t.w.size());
    }
    put(K.rows());
    put(width);
    for (auto &row : K.a)
      f.write((char *)row.data(), width);
    f.close();
    assert(f.good());
  }
  void read(string path) {
    ifstream f(path, ios::binary);
    assert(f.good());
    auto get = [&]() {
      int x;
      f.read((char *)&x, sizeof(x));
      assert(f.good());
      return x;
    };
    int old = get();
    assert(old == sec);
    int n = get();
    for (int i = 0; i < n; i++) {
      Shape g{0, sec / 10, sec % 10, {}};
      for (int k = 0; k < 9; k++)
        g.x.push_back(get());
      add(g, get());
    }
    int k = get(), d = get();
    assert(d == width);
    K = Matrix(k, d);
    for (auto &row : K.a)
      f.read((char *)row.data(), width);
    assert(f.good());
  }
};

struct Eliminate : Probe {
  int cap, minimum;
  map<Level, Dims> source, out;
  Stream seed;
  Eliminate(int sec) : Probe(sec), cap(640), minimum(2), seed(8, sec, 0, 0) {
    seed.read("incoming.log");
    for (auto &[g, d] : seed.all)
      if (g.h() == 8 || g.h() == 9) {
        auto z = level(g);
        if (g.h() == 8)
          source[z][g] = d;
        else if (get<0>(z) >= minimum)
          out[z][g] = d;
      }
    gen.seed(2714562);
  }
  // Evaluate one incoming current basis on the retained combinations of
  // earlier probes, then on the fresh probes. Each fusion contributes.
  void fill(Matrix &T, Basis &b, Test &t, int at, int prev, int nr) {
    bool common = t.offset < prev;
    for (auto &[u, a] : t.a)
      if (possible(b, u)) {
        unique_ptr<Basis> e;
        Basis *c = &b;
        if (b != u) {
          e = make_unique<Basis>(static_cast<const Shape &>(b));
          if (!reassign(b, u, *e))
            continue;
          c = e.get();
        }
        for (int off = 0; off < int(t.w.size()); off += 512) {
          int n = min(512, int(t.w.size()) - off);
          vector<Waves> w(t.w.begin() + off, t.w.begin() + off + n);
          Matrix V(c->cols.size(), n);
          diff(*c, a, V, w);
          int pos = t.offset + off;
          if (common) {
            assert(pos + n <= prev && nr == K.rows());
            Matrix KT(n, nr);
            for (int j = 0; j < nr; j++)
              for (int i = 0; i < n; i++)
                KT.a[i][j] = K.a[j][pos + i];
            Matrix R(V.rows(), nr);
            add_product(R, V, 0, KT, 0);
            for (int i = 0; i < V.rows(); i++)
              for (int j = 0; j < nr; j++) {
                auto &x = T.a[at + i][j];
                x = md(x + R.a[i][j]);
              }
          } else {
            for (int i = 0; i < V.rows(); i++)
              for (int j = 0; j < n; j++) {
                auto &x = T.a[at + i][nr + pos + j - prev];
                x = md(x + V.a[i][j]);
              }
          }
        }
      }
  }
  void block(const Level &z) {
    auto &input = source[z];
    auto &row = out[z];
    int n = 0, budget = 0;
    for (auto &[g, d] : input)
      n += d;
    for (auto &[g, d] : row)
      budget += d;
    string name = tag(z, 0, sec / 10, sec % 10);
    int old = width, nr = K.rows();
    int limit = max(128, n - seed.incoming[name] + min(cap, 520) + n / 25);
    for (auto &[g, d] : row)
      add(g, min(d + 12, int(1LL * limit * d / budget) + 32));
    int plus = width - old, cols = plus + nr;
    if (!cols)
      return;
    cerr << "start " << sec << " " << name << " old " << old << " width "
         << width << " map " << n << " x " << cols << " " << timer() << endl;
    // T has current columns in its rows. Its right kernel gives
    // combinations of probes annihilating the new current columns.
    Matrix next(cap, cols);
    int r;
    {
      Matrix T(n, cols);
      int at = 0;
      for (auto &[g, d] : input) {
        Basis b(g);
        b.build(d);
        assert(int(b.cols.size()) == d);
        for (auto &t : tests)
          fill(T, b, t, at, old, nr);
        at += d;
        cerr << "current " << g << " " << at << "/" << n << " " << timer()
             << endl;
      }
      assert(at == n);
      r = T.rank(&next).size();
    }
    // Earlier current columns vanish on all fresh probes by the order
    // of marked excesses. Restore the original probe coordinates.
    assert(next.rows());
    if (!nr)
      K = std::move(next);
    else {
      Matrix M(next.rows(), width);
      add_product(M, next, 0, K, 0);
      for (int i = 0; i < M.rows(); i++)
        copy_n(next.a[i].begin() + nr, plus, M.a[i].begin() + old);
      K = std::move(M);
    }
    assert(K.n == width);
    cout << "sector " << sec << " group " << name << " current " << n
         << " probes " << plus << " rank " << r << " left " << K.rows() << endl;
    cerr << "finished " << name << " rank " << r << " left " << K.rows() << " "
         << timer() << endl;
  }
  void run() {
    set<Level> order;
    for (auto &[z, v] : source)
      order.insert(z);
    for (auto &[z, v] : out)
      order.insert(z);
    // Smaller marked excesses first, in the reverse of the column test.
    for (auto &z : order)
      block(z);
    cout << "functionals " << K.rows() << " probes " << width << endl;
  }
};

void put(Matrix &A, string path) {
  ofstream f(path);
  assert(f.good());
  f << A.rows() << " " << A.n << endl;
  for (auto row : A.a) {
    for (int i = 0; i < A.n; i++)
      f << (i ? " " : "") << int(row[i]);
    f << endl;
  }
  f.close();
  assert(f.good());
}
void pair_with(Matrix &out, Matrix &values, const Probe &T, int pos) {
  Matrix W(values.n, T.K.rows());
  for (int i = 0; i < values.n; i++)
    for (int j = 0; j < T.K.rows(); j++)
      W.a[i][j] = T.K.a[j][pos + i];
  add_product(out, values, 0, W, 0);
}
// Pair the regenerated scalar rows with the final current annihilator.
Matrix gradient(const Probe &T, Archive &source) {
  Matrix out(source.K.rows(), T.K.rows());
  for (auto &t : T.tests) {
    Lifted lift(t.g, source);
    for (int j = 0; j < int(t.w.size()); j += 768) {
      int n = min(768, int(t.w.size()) - j);
      vector<Waves> w(t.w.begin() + j, t.w.begin() + j + n);
      auto values = lift.apply(source.K, w);
      pair_with(out, values, T, t.offset + j);
    }
    cerr << "gradient " << t.g << " " << timer() << endl;
  }
  return out;
}

int main(int argc, char **argv) {
  assert(argc >= 3);
  string mode = argv[1];
  int sec = atoi(argv[2]);
  assert(sec == 20 || sec == 11);
  if (mode == "current") {
    assert(argc == 4);
    Eliminate task(sec);
    task.run();
    task.write(argv[3]);
    return 0;
  }
  assert(mode == "gradient" && argc == 6);
  check_gradient(argv[4], sec);
  Probe T(sec);
  T.read(argv[3]);
  Archive scalar;
  scalar.read(argv[4]);
  auto values = gradient(T, scalar);
  put(values, argv[5]);
  auto rank = values.rank().size();
  cout << "gradient " << sec << " rows " << values.rows() << " cols "
       << values.n << " rank " << rank << endl;
}
