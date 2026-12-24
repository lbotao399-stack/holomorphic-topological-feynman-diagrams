#pragma once
#include "../planes/maps.hpp"
#include "../planes/chain.hpp"
#include <memory>
constexpr int TILE = 256;
using Level = decltype(level(Shape{}));
string tag(const Level &z, int r, int p, int q) {
  string a;
  auto &row = get<3>(z);
  int j = 0;
  for (int n : {p, q, r}) {
    if (!n)
      a += "-";
    for (int i = 0; i < n; i++)
      a += char('0' + row[j++]);
    a += "/";
  }
  return a.substr(0, a.size() - 1);
}
struct Stream {
  int h, sector, got = 0, total = 0, keep, extra;
  int r, p, q;
  Dims all;
  map<Shape, int> start;
  vector<Basis> bases;
  History K;
  Stream(int h, int sec, int hold, int limit)
      : h(h), sector(sec), keep(hold), extra(limit), r(sec / 100),
        p(sec / 10 % 10), q(sec % 10), all(dims(sec)) {}
  void push(const Level &z) {
    int before = total;
    string group = tag(z, r, p, q);
    Dims tests;
    for (auto &[s, n] : all)
      if (level(s) == z) {
        if (s.h() == h + 1)
          tests[s] = n;
        if (s.h() != h)
          continue;
        start[s] = total;
        auto &b = bases.emplace_back(s);
        b.build(n);
        total += b.cols.size();
      }
    int fresh = total - before, rows = fresh + K.rows(), cols = 0, cnt = 0;
    for (auto &[g, n] : tests)
      cnt += n;
    int limit = extra > 0 ? max(160, rows + extra) : cnt;
    for (auto &[g, n] : tests) {
      n = min(n + 12, int(double(n) * limit / cnt) + 24);
      cols += n;
    }
    if (!rows)
      return;
    cerr << "start " << sector << " " << group << " " << before << "+" << fresh
         << " compressed " << rows << "x" << cols << " " << timer() << endl;
    assert(rows <= 60000);
    Matrix next(keep, rows);
    int rank = 0;
    {
      Matrix T(cols, rows);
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
              if (off < before && !K.rows())
                continue;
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
        if (!jobs.empty())
          for (int at = 0; at < n; at += TILE) {
            int len = min(n - at, TILE);
            vector<Waves> w(len);
            for (auto &v : w)
              v = sample(g);
            Matrix reduced(0, len);
            auto apply = [&](const Layer *layer, Matrix &partial) {
              for (auto &job : jobs) {
                int off = job.off;
                if (layer ? (off < layer->begin || off >= layer->end())
                          : off < before)
                  continue;
                Matrix value(job.b->cols.size(), len);
                diff(*job.b, *job.actions, value, w);
                if (layer)
                  add_product(partial, layer->L,
                              layer->prev + off - layer->begin, value, 0);
                // One fresh column may arise from several different fused
                // shapes.
                else
                  for (int i = 0; i < value.rows(); i++)
                    for (int j = 0; j < len; j++) {
                      auto &v =
                          T.a[cursor + at + j][K.rows() + off - before + i];
                      v = md(v + value.a[i][j]);
                    }
              }
            };
            for (auto &layer : K.layers) {
              Matrix part(layer.L.rows(), len);
              if (layer.prev)
                add_product(part, layer.L, 0, reduced, 0);
              apply(&layer, part);
              reduced = std::move(part);
            }
            apply(nullptr, reduced);
            for (int i = 0; i < reduced.rows(); i++)
              for (int j = 0; j < len; j++)
                T.a[cursor + at + j][i] = reduced.a[i][j];
            if (n > 8000 && ((at / TILE) % 16 == 15 || at + len == n))
              cerr << "diff " << g << " " << at + len << "/" << n << " "
                   << timer() << endl;
          }
        cursor += n;
      }
      rank = T.rank(keep ? &next : nullptr).size();
    }
    got += rank;
    cout << "h " << h << " r " << sector << " group " << group << " fresh "
         << fresh << " rank " << rank << " cumulative " << got << endl;
    K.append(before, std::move(next));
  }
  void run() {
    set<Level, greater<Level>> order;
    int dim = 0;
    for (auto &[g, n] : all)
      if (g.h() == h || g.h() == h + 1) {
        if (g.h() == 8)
          dim += n;
        order.insert(level(g));
      }
    for (auto &z : order)
      push(z);
    cerr << "done " << sector << " " << h << " dim " << dim << " rank " << got
         << " " << timer() << endl;
  }
};
