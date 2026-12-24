#include "outgoing.hpp"

#include "crossing.hpp"
#define PROJECTED_TEST
#include "archive.hpp"

int main(int argc, char **argv) {
  assert(argc == 5);
  int low = atoi(argv[1]), sec = atoi(argv[2]), cut = atoi(argv[3]),
      extra = atoi(argv[4]);
  assert(sec == low + 10 || sec == low + 1);
  Stream high(MID, sec, 0, 400);
  high.limitrow = 7000;
  high.cutoff = cut;
  high.read("u" + to_string(sec) + ".log");
  high.run();
  int total = 0;
  map<Shape, int> offset;
  vector<Basis> selected;
  for (auto &[s, v] : high.chosen) {
    assert(!offset.count(s));
    offset[s] = total;
    auto &b = selected.emplace_back(s);
    b.desc = std::move(v);
    for (auto &d : b.desc)
      b.cols.push_back(b.expand(d, b.actions[d.pat]));
    total += b.cols.size();
    b.actions.clear();
    b.ids.clear();
  }
  assert(total == high.total && total == high.dim);
  Dims tests;
  int rows = 0;
  for (auto &[g, d] : high.all)
    if (g.h() == MID + 1 && get<0>(level(g)) >= cut) {
      rows += d + extra;
      tests[g] = d + extra;
    }
  cout << "cut " << cut << " candidates " << total << " rows " << rows << endl;
  Archive zero, old;
  zero.read("kernel0.bin");
  old.read("kernel" + to_string(low) + ".bin", zero.K.rows());
  int size = total + old.K.rows();
  assert(size < 60000 && rows < 60000);
  assert((long long)size * rows <= 850000000);
  gen.seed(8592396);
  Matrix out(rows, size);
  int cursor = 0;
  for (auto &[g, n] : tests) {
    auto plan = plans(g);
    Cross p, c;
    p.enter(g, zero.bases, zero.start);
    c.enter(g, old.bases, old.start);
    vector<Waves> w(n);
    for (auto &v : w)
      v = sample(g);
    for (auto &[t, seq] : plan)
      for (auto &b : selected)
        if (possible(b, t)) {
          auto off = offset.at(b);
          auto eval = [&](Basis &src) {
            Matrix V(src.cols.size(), n);
            diff(src, seq, V, w);
            for (int j = 0; j < n; j++)
              for (int k = 0; k < V.rows(); k++) {
                auto &v = out.a[cursor + j][off + k];
                v = md(v + V.a[k][j]);
              }
          };
          if (b == t)
            eval(b);
          else {
            Basis v(static_cast<const Shape &>(b));
            if (reassign(b, t, v))
              eval(v);
          }
        }
    Matrix sum = c.evaluate(g, w, old.K);
    Matrix head = p.evaluate(g, w, zero.K);
    add_product(sum, old.K, 0, head, 0);
    for (int j = 0; j < n; j++)
      for (int k = 0; k < sum.rows(); k++) {
        out.a[cursor + j][total + k] = sum.a[k][j];
      }
    cursor += n;
    cerr << "projection " << cursor << "/" << rows << " " << timer() << endl;
  }
  assert(cursor == rows);
  // Pivot positions within one panel need not be ordered. Measure the
  // restricted rank directly, with exactly the same probes and columns.
  Matrix restricted(rows, total);
  for (int i = 0; i < rows; i++)
    copy_n(out.a[i].begin(), total, restricted.a[i].begin());
  int diag = int(restricted.rank().size());
  Row piv = out.rank();
  int gain = int(piv.size()) - diag;
  cout << "low " << low << " high " << sec << " rank " << piv.size()
       << " diagonal " << diag << " gain " << gain << endl;
}
