#include "maps.hpp"

constexpr int TILE = 256;
int weight(const Shape &g) {
  return accumulate(g.x.begin() + g.l(), g.x.end(), 0);
}
string group(const Shape &g) {
  string s;
  for (int j = g.l(); j < g.h(); j++)
    s += char('0' + g.x[j]);
  return s;
}
struct Group {
  int lo, hi;
  string tag;
  int keep, limit;
  string ordinary;
  int sector;

  bool match(const Shape &g) const {
    if (g.r != sector)
      return false;
    if (!ordinary.empty()) {
      string a;
      for (int i = 0; i < g.l(); i++)
        a += char('0' + g.x[i]);
      if (("|" + ordinary + "|").find("|" + a + "|") == string::npos)
        return false;
    }
    return weight(g) >= lo && weight(g) <= hi &&
           (tag == "-" ||
            ("|" + tag + "|").find("|" + group(g) + "|") != string::npos);
  }
  string name() const {
    return (tag == "-" ? to_string(lo) + "to" + to_string(hi) : tag) +
           (ordinary.empty() ? "" : "_" + ordinary) + "." + to_string(sector);
  }
};
struct Stream {
  int h, dist, got = 0, total = 0;
  Dims all;
  map<Shape, int> start;
  vector<Basis> bases;
  History K;
  Stream(int h, int d) : h(h), dist(d) { all = dims(dist); }
  set<Shape> earlier;
  void push(Group g, bool layout) {
    int before = total;
    int cnt = 0;
    Dims tests;
    set<Shape> required;
    for (auto [s, n] : all)
      if (g.match(s) && s.h() == h + 1) {
        cnt += n;
        tests[s] = n;
        for (auto &[src, unused] : plans(s))
          required.insert(src);
      }
    for (auto [s, n] : all)
      if (s.h() == h && !start.count(s)) {
        if (s.r != g.sector)
          continue;
        if (h == 7 && g.ordinary.empty() ? !g.match(s) : !required.count(s))
          continue;
        assert(!earlier.count(s));
        start[s] = total;
        if (layout)
          continue;
        bases.emplace_back(s);
        Basis &b = bases.back();
        b.build(n);
        total += b.cols.size();
        b.marked.clear();
        b.perms.clear();
        b.ids.clear();
      }
    assert(!tests.empty());
    earlier.insert(required.begin(), required.end());
    if (layout)
      return;
    int fresh = total - before;
    int rows = K.rows() + fresh;
    int cols = 0;
    for (auto &[s, n] : tests) {
      if (g.limit > 0)
        n = min(n + 8, int(double(n) * g.limit / cnt) + 64);
      else
        n += 8;
      cols += n;
    }
    cerr << "start " << g.name() << " " << before << "+" << fresh
         << " compressed " << rows << "x" << cols << " " << timer() << endl;
    int rk = 0;
    Matrix next(g.keep, rows);
    {
      Matrix T(cols, rows);
      int cursor = 0;
      for (auto [s, num] : tests) {
        auto p = plans(s);
        for (int t = 0; t < num; t += TILE) {
          int len = min(TILE, num - t);
          vector<Waves> waves(len);
          for (auto &w : waves) {

            do {
              w = sample(s);
            } while (any_of(w.begin(), w.begin() + s.l(),
                            [](const Wave &v) { return v.u == Vec{}; }));
          }
          Matrix reduced(0, len);
          auto apply = [&](const Layer *layer, Matrix &partial) {
            for (auto &b : bases) {
              Shape src = b;
              if (!p.count(src))
                continue;
              int off = start.at(b);
              if (layer ? (off < layer->begin || off >= layer->end())
                        : off < before)
                continue;
              Matrix x(b.cols.size(), len);
              diff(b, s, p.at(src), x, 0, 0, len, waves);
              if (layer)
                add_product(partial, layer->L, layer->prev + off - layer->begin,
                            x, 0);
              else
                for (int i = 0; i < x.rows(); i++)
                  for (int j = 0; j < len; j++)
                    T.a[cursor + t + j][K.rows() + off - before + i] =
                        x.a[i][j];
            }
          };
          for (const auto &layer : K.layers) {
            Matrix partial(layer.L.rows(), len);
            if (layer.prev)
              add_product(partial, layer.L, 0, reduced, 0);
            apply(&layer, partial);
            reduced = std::move(partial);
          }
          apply(nullptr, reduced);
          for (int i = 0; i < reduced.rows(); i++)
            for (int j = 0; j < len; j++)
              T.a[cursor + t + j][i] = reduced.a[i][j];
          if ((t / TILE) % 8 == 7 || t + len == num)
            cerr << "diff " << s << " " << t + len << "/" << num << " "
                 << timer() << endl;
        }
        cursor += num;
      }
      assert(cursor == cols);
      rk = T.rank(g.keep ? &next : nullptr).size();
    }
    got += rk;
    cout << "h " << h << " r " << dist / 10 << " s " << dist % 10 << " group "
         << g.name() << " fresh " << fresh << " rank " << rk << " cumulative "
         << got << endl;
    K.append(before, std::move(next));
    cerr << "rank " << g.name() << " " << timer() << endl;
  }
};
