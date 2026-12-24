#include "lifted.hpp"
#include "../../three/low/free.hpp"
// Keep the original current pivots first. Each surviving scalar combination
// has an explicit correction in the preceding current columns.
struct Coupled : Stream {
  using Stream::Stream;
  int maximum = 0;
  int step = 0;
  bool done() const {
    return step >= maximum || projection.n - projection.rows() == 90;
  }

  Archive scalar;
  Matrix active{0, 0}, projection{0, 0}, carry{0, 0};
  void watch(string file) {
    assert(outer && sector == 10 && total == 47 && MARK == 1);
    scalar.read(file);
    active = std::move(scalar.K);
    int n = active.rows();
    assert(n == 170 && active.n == 30672);
    projection = Matrix(n, n);
    carry = Matrix(n, total);
    for (int i = 0; i < n; i++)
      projection.a[i][i] = 1;
    cerr << "scalar " << n << " x " << active.n << endl;
  }
  // Kernel rows on the ordinary free coordinates give the next current test.
  // The remaining rows eliminate the appended coefficients and update both
  // their scalar columns and the current corrections.
  int extend(Matrix &T, Matrix &next, int debt, int pad, int side, int before) {
    int old = K.rows(), base = old + total - before;
    assert(!K.first && outer && projection.rows() == side && T.n == pad + side);
    Matrix joint(0, 0);
    auto piv = T.rank(&joint);
    int rank =
        count_if(piv.begin(), piv.end(), [&](int v) { return v < base; });
    for (int v : piv)
      assert(v < base || v >= pad);
    int rem = side - (int(piv.size()) - rank);
    int pure = joint.rows() - rem;
    assert(rem >= 0 && pure == pad - rank);
    take_free_rows(joint, next, base, rank, debt, margin);
    Matrix V(rem, side), C(rem, total), B(rem, old);
    for (int i = 0; i < rem; i++) {
      auto row = joint.a[pure + i];
      copy_n(row.begin() + pad, side, V.a[i].begin());
      copy_n(row.begin() + old, total - before, C.a[i].begin() + before);
      copy_n(row.begin(), old, B.a[i].begin());
    }
    if (rem) {
      if (before)
        add_product(C, V, 0, carry, 0);
      for (auto it = K.layers.rbegin(); it != K.layers.rend(); it++) {
        Matrix P(rem, it->L.n);
        add_product(P, B, 0, it->L, 0);
        for (int i = 0; i < rem; i++)
          for (int k = it->prev; k < it->L.n; k++) {
            auto &x = C.a[i][it->begin + k - it->prev];
            x = md(x + P.a[i][k]);
          }
        B = Matrix(rem, it->prev);
        for (int i = 0; i < rem; i++)
          copy_n(P.a[i].begin(), it->prev, B.a[i].begin());
      }
      if (rem < side) {
        Matrix X(rem, projection.n), A(rem, active.n);
        add_product(X, V, 0, projection, 0);
        add_product(A, V, 0, active, 0);
        projection = std::move(X);
        active = std::move(A);
      } else {
        for (int i = 0; i < rem; i++)
          for (int j = 0; j < side; j++)
            assert(V.a[i][j] == (i == j));
      }
    } else {
      projection = Matrix(0, projection.n);
      active = Matrix(0, active.n);
    }
    carry = std::move(C);
    return rank;
  }
  void block(string group, const Dims &freshlist, Dims tests, int goal,
             bool partial) {
    int before = total;
    for (auto &[s, n] : freshlist) {
      assert(!start.count(s));
      start[s] = total;
      auto &b = bases.emplace_back(s);
      b.build(n, n + n / 8 + 96);
      total += b.cols.size();
    }
    int fresh = total - before, rows = fresh + K.rows(), cols = 0, cnt = 0;
    for (auto &[g, n] : tests)
      cnt += n;
    int debt = max(0, goal - got);
    assert(h == 8 && extra == 450);
    int limit = max(60, min(rows, debt) + extra + debt / 12);
    if (partial)
      limit = max(limit, int(1.08 * rows) + extra);
    for (auto &[g, n] : tests) {
      n = min(n + 12, int(double(n) * limit / cnt) + 24);
      cols += n;
    }
    assert(rows > 0);
    cerr << "start " << sector << " " << group << " " << before << "+" << fresh
         << " compressed " << rows << "x" << cols << " " << timer() << endl;
    assert(rows <= 60000 && cols <= 60000);
    Matrix next(0, 0);
    int rank = 0;
    {
      int side = projection.rows();
      assert(side > 0);
      int pad = (rows + 159) / 160 * 160;
      Matrix T(cols, pad + side);
      int cursor = 0;
      for (auto &[g, n] : tests) {
        auto a = plans(g);
        struct Work {
          Basis *b;
          int off;
          vector<Action> *actions;
        };
        vector<Work> jobs;
        vector<unique_ptr<Basis>> offdiag;
        for (auto &b : bases)
          for (auto &[t, seq] : a)
            if (possible(b, t)) {
              int off = start.at(b);
              if (off >= before)
                assert(b == t);
              if (b == t)
                jobs.push_back({&b, off, &seq});
              else {
                auto v = make_unique<Basis>(static_cast<const Shape &>(b));
                v->cols.clear();
                v->desc.clear();
                v->bundles.clear();
                v->packed.clear();
                if (reassign(b, t, *v)) {
                  jobs.push_back({v.get(), off, &seq});
                  offdiag.push_back(std::move(v));
                }
              }
            }
        assert(outer && !outer->outer && !K.first && K.rows());
        Cross previous;
        previous.enter(g, outer->bases, outer->start);
        Lifted gradient(g, scalar);
        for (int at = 0; at < n; at += TILE) {
          int len = min(n - at, TILE);
          vector<Waves> w(len);
          for (auto &v : w)
            v = sample(g);
          Matrix reduced(0, len);
          Matrix rhs = gradient.apply(active, w);
          auto apply = [&](const Layer *layer, Matrix &partial) {
            for (auto &job : jobs) {
              int off = job.off;
              if (layer ? (off < layer->begin || off >= layer->end())
                        : off < before)
                continue;
              Matrix value(job.b->cols.size(), len);
              diff(*job.b, *job.actions, value, w);
              if (layer)
                add_product(rhs, carry, off, value, 0);
              if (layer)
                add_product(partial, layer->L, layer->prev + off - layer->begin,
                            value, 0);
              else
                for (int i = 0; i < value.rows(); i++)
                  for (int j = 0; j < len; j++) {
                    auto &a = T.a[cursor + at + j][K.rows() + off - before + i];
                    a = md(a + value.a[i][j]);
                  }
            }
          };
          for (auto &layer : K.layers) {
            Matrix part(layer.L.rows(), len);
            if (layer.prev)
              add_product(part, layer.L, 0, reduced, 0);
            else {
              assert(layer.begin == 0);
              Matrix prev = previous.evaluate(g, w, outer->K.layers.front().L,
                                              outer->K.first);
              add_product(part, layer.L, 0, prev, 0);
              add_product(rhs, carry, 0, prev, 0);
            }
            apply(&layer, part);
            reduced = std::move(part);
          }
          apply(nullptr, reduced);
          for (int i = 0; i < reduced.rows(); i++)
            for (int j = 0; j < len; j++)
              T.a[cursor + at + j][i] = reduced.a[i][j];
          for (int i = 0; i < side; i++)
            for (int j = 0; j < len; j++)
              T.a[cursor + at + j][pad + i] = rhs.a[i][j];
          if (n > 8000 && ((at / TILE) % 16 == 15 || at + len == n))
            cerr << "diff " << g << " " << at + len << "/" << n << " "
                 << timer() << endl;
        }
        cursor += n;
      }
      rank = extend(T, next, debt, pad, side, before);
      cout << "gradient " << group << " " << projection.n - projection.rows()
           << " / " << projection.n << endl;
    }
    ++step;
    got += rank;
    cout << "h " << h << " r " << sector << " group " << group << " fresh "
         << fresh << " rank " << rank << " cumulative " << got << endl;
    assert(next.rows());
    K.append(before, std::move(next));
    cerr << "result " << group << " rank " << rank << " target " << goal
         << " got " << got << " keep " << K.rows() << " " << timer() << endl;
  }
  void push(const Level &z) {
    string name = tag(z, r, p, q);
    Dims src, targets;
    int old = target, allcols = 0;
    for (auto &[g, n] : all)
      if (level(g) == z) {
        if (g.h() == h) {
          src[g] = n;
          allcols += n;
        }
        if (g.h() == h + 1)
          targets[g] = n;
      }
    target += allcols - incoming[name];
    dim += allcols;
    if (allcols + K.rows() <= limitrow || targets.size() <= 1) {
      block(name, src, targets, target, false);
      return;
    }
    int phase = 0, opened = 0;
    while (!targets.empty() && !done()) {
      Dims group, active;
      int num = K.rows();
      while (!targets.empty()) {
        auto [g, n] = *targets.begin();
        auto a = plans(g);
        Dims take;
        int add = 0;
        for (auto &[s, d] : src)
          for (auto &[t, seq] : a)
            if (possible(s, t)) {
              take[s] = d;
              add += d;
              break;
            }
        if (!group.empty() && num + add > limitrow)
          break;
        group[g] = n;
        targets.erase(g);
        num += add;
        opened += add;
        for (auto &[s, d] : take) {
          src.erase(s);
          active[s] = d;
        }
        if (num >= limitrow)
          break;
      }
      if (targets.empty())
        active.insert(src.begin(), src.end());
      int goal = targets.empty() ? target : min(target, old + opened);
      block(name + "." + to_string(phase++), active, group, goal,
            !targets.empty());
    }
  }
  void run() {
    set<Level, greater<Level>> order;
    for (auto &[g, n] : all)
      if (g.h() == h || g.h() == h + 1)
        order.insert(level(g));
    for (auto &z : order) {
      if (done())
        break;
      push(z);
    }
    cerr << "done " << sector << " " << h << " dim " << dim << " target "
         << target << " rank " << got << " gap " << target - got << " "
         << timer() << endl;
  }
};
int main(int argc, char **argv) {
  assert(argc == 4);
  int bound = atoi(argv[3]);
  assert(0 <= bound && bound <= 16);
  if (!bound) {
    check_gradient(argv[1], 10);
    return 0;
  }
  Stream zero(8, 0, 128, 320);
  zero.margin = 42;
  zero.limitrow = 12200;
  zero.read("incoming.log");
  zero.run();
  assert(zero.K.rows() == 47 && zero.got == 8180);
  Coupled one(8, 10, 720, 450);
  one.read("incoming.log");
  one.margin = 42;
  one.limitrow = 12200;
  one.attach(zero);
  one.watch(argv[1]);
  gen.seed(765417);
  one.maximum = bound;
  one.run();
  assert(one.step == bound || one.done());
  ofstream f(argv[2]);
  auto &P = one.projection;
  f << P.rows() << " " << P.n << endl;
  for (auto row : P.a) {
    for (int i = 0; i < P.n; i++)
      f << (i ? " " : "") << int(row[i]);
    f << endl;
  }
  f.close();
  assert(f.good());
}
