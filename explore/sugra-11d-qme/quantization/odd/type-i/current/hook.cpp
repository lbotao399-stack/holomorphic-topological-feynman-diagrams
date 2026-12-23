#include "hook.hpp"
// Lie transport on the integrated current quotient. Number vectors first.
int main(int argc, char **argv) {
  assert(argc == 5);
  int h = stoi(argv[1]) + 1, r = stoi(argv[2]), n = stoi(argv[3]),
      count = stoi(argv[4]);
  assert(0 < n && n <= 12083 && 0 < count && count <= 11000);
  Shape g{h, r};
  Basis b({h - 1, r});
  b.build(n);
  Matrix res(n, count);
  vector<Waves> w(count);
  for (auto &a : w)
    a = sample(g);
  int mult[W];
  fill(mult, mult + W, 1);
  for (int l = 0; l < count; l += W) {
    int len = min(count - l, W);
    for (int exch = 0; exch < 2; exch++) {
      if (exch)
        for (int t = 0; t < len; t++)
          swap(w[l + t][h], w[l + t][h + r]);
      for (int i = 0; i < h; i++)
        for (int j = i + 1; j < g.k(); j++) {
          bool br = j < h;
          for (int t = 0; t < len; t++) {
            auto const &src = w[l + t];
            auto const &x = src[i];
            auto const &y = src[j];
            Waves v;
            int k = 0;
            auto add = [&]() {
              v[k].p = lin(x.p, y.p);
              v[k++].u = br ? lin(y.u, x.u, dot(y.p, x.u), -dot(x.p, y.u))
                            : lin(y.u, y.p, dot(y.p, x.u), -dot(y.u, x.u));
            };
            if (br)
              add();
            for (int z = 0; z < h; z++)
              if (z != i && z != j)
                v[k++] = src[z];
            for (int z = h; z < g.k(); z++)
              if (z == j)
                add();
              else
                v[k++] = src[z];
            assert(k == b.k());
            b.load(v, t);
          }
          b.eval(br ? sign(i + j) : -sign(i), mult, res, 0, l, len);
        }
    }
    if (l % 512 == 0)
      cerr << "diff " << b << " -> " << g << " " << l + len << "/" << count
           << " " << timer() << endl;
  }
  int rank = res.rank().size();
  cout << "vectors " << h - 1 << " forms " << r << " source " << n << " tests "
       << count << " rank " << rank << endl;
}
