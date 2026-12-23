#include "scalar.hpp"

void direct(Input &u) {
  auto &part = u.name;
  int code = 10 * u.r + u.s;
  vector<Basis> b;
  map<Shape, int> start;
  int old = 0;
  for (auto &[g, n] : u.d)
    if (g.h() == 8) {
      start[g] = old;
      b.emplace_back(g);
      auto &v = b.back();
      v.build(n);
      v.marked.clear();
      v.perms.clear();
      v.ids.clear();
      old += v.cols.size();
    }
  int budget = max(0, u.budget());
  int ask = max((budget * 119) / 100 + 48, int(0.7 * old));
  Dims tests;
  int total = 0;
  for (auto &[g, n] : u.d)
    if (g.h() == 9) {
      int count = min(n + 8, int(double(n) * ask / u.n[9]) + 36);
      total += count;
      tests[g] = count;
    }
  cerr << "start " << code << " " << part << " " << old << "/" << u.n[8]
       << " x " << total << " goal " << budget << " " << timer() << endl;
  Matrix T(old, total);
  int pos = 0;
  for (auto &[g, n] : tests) {
    auto p = plans(g);
    for (int j = 0; j < n; j += 256) {
      int count = min(n - j, 256);
      vector<Waves> w(count);
      for (auto &a : w)
        do {
          a = sample(g);
        } while (any_of(a.begin(), a.begin() + g.l(),
                        [](const Wave &t) { return t.u == Vec{}; }));
      for (auto &v : b)
        if (p.count(v))
          diff(v, g, p.at(v), T, start.at(v), pos, count, w);
      pos += count;
    }
    cerr << "diff " << part << " " << g << " " << pos << "/" << total << " "
         << timer() << endl;
  }
  assert(pos == total);
  b.clear();
  int rank = T.rank().size();
  u.report(old, total, rank);
}

void byProfile(Input &u) {
  auto &part = u.name;
  int code = 10 * u.r + u.s;
  vector<Basis> b;
  map<Shape, int> start;
  History K;
  int total = 0, rank = 0, probes = 0, at = 0;
  int stages = 0;
  for (auto &[g, n] : u.d)
    if (g.h() == 9)
      stages++;
  for (auto &[g, n] : u.d)
    if (g.h() == 9) {
      auto p = plans(g);
      int old = total;
      for (auto &[v, d] : u.d)
        if (v.h() == 8 && p.count(v) && !start.count(v)) {
          start[v] = total;
          b.emplace_back(v);
          auto &x = b.back();
          x.build(d);
          x.marked.clear();
          x.perms.clear();
          x.ids.clear();
          total += x.cols.size();
        }
      int width = K.rows() + total - old;
      int ask = min(n + 8, int(width * 1.04) + 64);
      bool last = ++at == stages;
      if (last)
        ask = min(ask, max(128, u.budget() - rank + 280));
      probes += ask;
      cerr << "start " << code << " " << part << " " << g << " " << K.rows()
           << "+" << total - old << " x " << ask << " " << timer() << endl;
      Matrix next(0, 0);
      {
        Matrix T(ask, width);
        for (int j = 0; j < ask; j += 256) {
          int count = min(ask - j, 256);
          vector<Waves> w(count);
          for (auto &a : w)
            do {
              a = sample(g);
            } while (any_of(a.begin(), a.begin() + g.l(),
                            [](const Wave &t) { return t.u == Vec{}; }));
          Matrix reduced(0, count);
          auto apply = [&](const Layer *layer, Matrix &partial) {
            for (auto &v : b)
              if (p.count(v)) {
                int off = start.at(v);
                if (layer ? (off < layer->begin || off >= layer->end())
                          : off < old)
                  continue;
                Matrix x(v.cols.size(), count);
                diff(v, g, p.at(v), x, 0, 0, count, w);
                if (layer)
                  add_product(partial, layer->L,
                              layer->prev + off - layer->begin, x, 0);
                else
                  for (int t = 0; t < x.rows(); t++)
                    for (int q = 0; q < count; q++)
                      T.a[j + q][K.rows() + off - old + t] = x.a[t][q];
              }
          };
          for (auto &layer : K.layers) {
            Matrix partial(layer.L.rows(), count);
            if (layer.prev)
              add_product(partial, layer.L, 0, reduced, 0);
            apply(&layer, partial);
            reduced = std::move(partial);
          }
          apply(nullptr, reduced);
          for (int t = 0; t < reduced.rows(); t++)
            for (int q = 0; q < count; q++)
              T.a[j + q][t] = reduced.a[t][q];
          if ((j + count) % 4096 == 0 || j + count == ask)
            cerr << "diff " << g << " " << j + count << "/" << ask << " "
                 << timer() << endl;
        }
        rank += T.rank(last ? nullptr : &next).size();
      }
      if (!last)
        K.append(old, std::move(next));
      cerr << "rank " << part << " " << g << " " << rank << " " << timer()
           << endl;
    }
  u.report(total, probes, rank);
}

int main(int argc, char **argv) {
  assert(argc >= 4);
  int code = 10 * atoi(argv[1]) + atoi(argv[2]);
  for (int i = 3; i < argc; i++) {
    string part = argv[i];
    gen.seed(76143111 + std::stoi(part, nullptr, 16) * 3 + 19 * code);
    Input u(code, part);
    kernel_padding = u.staged() ? 12 : 0;
    if (u.staged())
      byProfile(u);
    else
      direct(u);
  }
}
