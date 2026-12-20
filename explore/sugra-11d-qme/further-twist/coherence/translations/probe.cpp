// Bounded checks of relative boundary entries, invariant projections and
// layers. There is no whole-complex elimination.
#define main production_entrypoint
#include "ranks.cpp"
#undef main
void show(const Profile &p, const Word &w) {
  for (int i = 0; i < int(p.size()); ++i)
    cout << " " << int(p[i]) << "," << int(w[i]);
  cout << "\n";
}
int main(int argc, char **argv) {
  assert(argc == 2);
  prime = stoi(argv[1]);
  tables();
  for (int n = 1; n <= 15; ++n) {
    Chains c(22, n);
    for (const auto &[shape, block] : c.blocks) {
      cout << "D " << block.sh.dim << " " << block.sh.zero;
      for (int d : shape)
        cout << " " << d;
      cout << "\n";
    }
  }
  for (auto [r, cap] : vector<pair<int, int>>{{22, 1}, {24, 0}}) {
    translations = cap;
    for (int n = 1; n <= 15; ++n) {
      Chains c(r, n);
      cout << "C " << r << " " << cap << " " << n << " " << c.dimension << "\n";
    }
  }
  translations = 2;
  int serial = 0;
  for (auto [r, n] :
       vector<pair<int, int>>{{22, 9}, {22, 10}, {24, 7}, {24, 8}}) {
    Chains c(r, n), d(r, n - 1);
    // Record the raw exterior output even on zero-dimensional quotient blocks.
    for (auto &[p, b] : d.blocks)
      b.sh.dim = 1;
    for (auto &[shape, block] : c.blocks) {
      if (block.sh.dim == 0 || (r == 24 && shape.front() == 1))
        continue;
      Evaluation e(block.sh);
      auto selected = e.basis();
      for (int k = 0; k < min(int(selected.size()), 3); ++k) {
        auto w = selected[(k * int(selected.size())) / 3];
        cout << "W " << serial;
        show(shape, w);
        auto cov = e(w);
        cout << "A " << serial;
        for (int j = 0; j < block.sh.dim; ++j)
          cout << " " << int(cov[j]);
        cout << "\n";
        d.hit(serial++, shape, w);
      }
    }
    for (auto &[shape, block] : d.blocks)
      for (auto &term : block.entries) {
        cout << "B " << term.source << " " << term.coeff;
        show(shape, term.word);
      }
  }
  for (auto &[dm, f] : fibres) {
    cout << "H " << f.d << " " << f.m;
    for (auto h : f.heads)
      cout << " " << h;
    cout << "\n";
    for (auto &z : f.sub) {
      cout << "V " << z.weight;
      for (int i = 0; i < f.m; i++)
        cout << " " << int(z.cols[i]);
      for (auto a : z.values)
        cout << " " << int(a);
      cout << "\n";
    }
  }
  for (auto &[q, c] : couplings) {
    cout << "T " << c.a << " " << c.b << " " << c.s;
    for (auto f : c.table)
      cout << " " << int(f);
    cout << "\n";
  }
}
