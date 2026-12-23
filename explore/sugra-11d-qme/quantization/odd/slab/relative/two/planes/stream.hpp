#pragma once
#include "maps.hpp"

#include "chain.hpp"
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
#include "crossing.hpp"
struct Stream {
  int h, sector, got = 0, total = 0, keep, extra;
  int r, p, q;
  Dims all;
  int target = 0, dim = 0;
  Stream *outer = nullptr;

  void attach(Stream &last) {
    assert(last.h == h && last.r == r && p + q == last.p + last.q + 1);
    assert(last.K.rows());
    last.K.merge();
    outer = &last;
    if (h == 7 && last.K.rows() > 48) {
      auto &data = last.K.layers.front().L;
      data.a.resize(48);
    }
    total = last.K.rows();
    Matrix init(total, total);
    for (int i = 0; i < total; i++)
      init.a[i][i] = 1;
    K.append(0, std::move(init));
    target = last.target - last.got;
  }
  map<string, int> incoming;
  int margin = 16;
  int limitrow = 19000;

  void read(string path) {
    ifstream f(path);
    string tmp, group;
    int a, b, c, rank, acc, last = 0;
    while (f >> tmp >> a >> tmp >> b >> tmp >> group >> tmp >> c >> tmp >>
           rank >> tmp >> acc) {
      assert(a == 7);
      if (b != sector)
        continue;
      assert(last + rank == acc);
      incoming[group] = rank;
      last = acc;
    }
    assert(f.eof() && last > 0);
  }

  map<Shape, int> start;
  vector<Basis> bases;
  History K;
  Stream(int h, int sec, int hold, int limit)
      : h(h), sector(sec), keep(hold), extra(limit), r(sec / 100),
        p(sec / 10 % 10), q(sec % 10), all(dims(sec)) {}
  void block(string group, const Dims &freshlist, Dims tests, int goal,
             bool partial) {
    int before = total;
    for (auto &[s, n] : freshlist) {
      assert(!start.count(s));
      start[s] = total;
      auto &b = bases.emplace_back(s);
      auto old = b.actions;
      b.build(n, n + n / 8 + 96);
      if (sector == 20 && h == 8) {
        string w;
        for (int d : b.whole())
          w += char('0' + d);
        int mark = s.x[s.n()] * 10 + s.x[s.n() + 1];
        if ((w == "11122333" && mark == 33) ||
            ((w == "11222233" || w == "11122234") && mark == 23)) {
          b.actions = std::move(old);
          int initial = b.cols.size();
          for (int k = 0; k < 1200 && int(b.cols.size()) < initial + 32; k++)
            b.generate();
          b.actions.clear();
          b.ids.clear();
          b.marked.clear();
        }
      }
      total += b.cols.size();
    }
    int fresh = total - before, rows = fresh + K.rows(), cols = 0, cnt = 0;
    for (auto &[g, n] : tests)
      cnt += n;
    int debt = max(0, goal - got);
    int limit = extra > 0
                    ? max(60, (h == 7 ? rows + extra
                                      : min(rows, debt) + extra + debt / 12))
                    : cnt;
    if (partial && extra > 0)
      limit = max(limit, int(1.08 * rows) + extra);
    for (auto &[g, n] : tests) {
      n = min(n + 12, int(double(n) * limit / cnt) + 24);
      cols += n;
    }
    if (!rows)
      return;
    cerr << "start " << sector << " " << group << " " << before << "+" << fresh
         << " compressed " << rows << "x" << cols << " " << timer() << endl;
    assert(rows <= 60000 && cols <= 60000);
    Matrix next = h == 7 ? Matrix(keep, rows) : Matrix(0, 0);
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
              if (off >= before)
                assert(b == t);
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
        vector<pair<unique_ptr<Cross>, Stream *>> prefix;
        for (Stream *o = outer; o; o = o->outer) {
          auto cross = make_unique<Cross>();
          cross->enter(g, o->bases, o->start);
          prefix.emplace_back(std::move(cross), o);
        }
        if (outer || !jobs.empty())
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
                else
                  for (int i = 0; i < value.rows(); i++)
                    for (int j = 0; j < len; j++) {
                      auto &a =
                          T.a[cursor + at + j][K.rows() + off - before + i];
                      a = md(a + value.a[i][j]);
                    }
              }
            };
            for (auto &layer : K.layers) {
              Matrix part(layer.L.rows(), len);
              if (layer.prev)
                add_product(part, layer.L, 0, reduced, 0);
              else if (outer) {
                assert(layer.begin == 0);
                Matrix prev(0, len);
                for (auto it = prefix.rbegin(); it != prefix.rend(); it++) {
                  auto &[cross, o] = *it;
                  auto &basis = o->K.layers.front().L;
                  Matrix C = cross->evaluate(g, w, basis, o->K.first);
                  if (prev.rows()) {
                    assert(!o->K.first);
                    add_product(C, basis, 0, prev, 0);
                  }
                  prev = std::move(C);
                }
                add_product(part, layer.L, 0, prev, 0);
              }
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
      rank = T.rank(&next, nullptr, h == 7 ? -1 : debt, margin).size();
    }
    got += rank;
    cout << "h " << h << " r " << sector << " group " << group << " fresh "
         << fresh << " rank " << rank << " cumulative " << got << endl;
    if (next.rows()) {
      K.append(before, std::move(next));
    } else {
      K.clear(total);
      start.clear();
      bases.clear();
      outer = nullptr;
    }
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
    if (h == 7 || allcols + K.rows() <= limitrow || targets.size() <= 1) {
      block(name, src, targets, target, false);
      return;
    }
    int phase = 0, opened = 0;
    while (!targets.empty()) {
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
      push(z);
    }
    cerr << "done " << sector << " " << h << " dim " << dim << " target "
         << target << " rank " << got << " gap " << target - got << " "
         << timer() << endl;
  }
};
