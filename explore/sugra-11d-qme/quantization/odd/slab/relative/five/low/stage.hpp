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
  string ordinary{};
  int flag = -1;
  bool cut = false;
  bool match(const Shape &g) const {
    if (g.flag != flag)
      return false;
    if (!ordinary.empty()) {
      string a;
      for (int i = 0; i < g.l(); i++)
        a += char('0' + g.x[i]);
      if (("|" + ordinary + "|").find("|" + a + "|") == string::npos)
        return false;
    }
    return weight(g) >= lo && weight(g) <= hi &&
           (tag == "-" || group(g) == tag);
  }
  string name() const {
    return (tag == "-" ? to_string(lo) + "to" + to_string(hi) : tag) +
           (ordinary.empty() ? "" : "_" + ordinary) +
           (flag < 0 ? "" : "." + to_string(flag));
  }
};
void add_product(Matrix &out, const Matrix &left, int off, const Matrix &right,
                 int dest) {
  int m = left.rows(), n = right.n, u = right.rows();
  assert(out.rows() == m && out.n >= dest + n && left.n >= off + u);
  constexpr int chunk = 4096;
  static_assert(chunk * (P - 1) * (P - 1) < (1 << 24));
  for (int j0 = 0; j0 < n; j0 += 768) {
    int count = min(n - j0, 768);
    vector<float> block(m * count);
    for (int t = 0; t < u; t += chunk) {
      int z = min(chunk, u - t);
      vector<float> A(m * z), B(z * count);
      for (int i = 0; i < m; i++)
        for (int j = 0; j < z; j++)
          A[i * z + j] = left.a[i][off + t + j];
      for (int i = 0; i < z; i++)
        for (int j = 0; j < count; j++)
          B[i * count + j] = right.a[i + t][j0 + j];
      cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, count, z, 1,
                  A.data(), z, B.data(), count, 0, block.data(), count);
      for (int i = 0; i < m; i++)
        for (int j = 0; j < count; j++) {
          auto &v = out.a[i][dest + j0 + j];
          v = md(v + int(block[i * count + j]));
        }
    }
  }
}
Matrix propagate(const Matrix &old, const Matrix &next, int fresh) {
  if (!next.rows())
    return Matrix(0, 0);
  assert(next.n == old.rows() + fresh);
  Matrix out(next.rows(), old.n + fresh);
  if (old.rows())
    add_product(out, next, 0, old, 0);
  for (int i = 0; i < out.rows(); i++)
    copy(next.a[i].begin() + old.rows(), next.a[i].end(),
         out.a[i].begin() + old.n);
  return out;
}
struct Layer {
  int begin, prev;
  Matrix L;
  int end() const { return begin + L.n - prev; }
};
struct History {
  vector<Layer> layers;
  int first = 0;
  void clear(int at) {
    first = at;
    layers.clear();
  }
  int rows() const { return layers.empty() ? 0 : layers.back().L.rows(); }
  void merge() {
    if (layers.size() <= 1)
      return;
    int end = layers.back().end(), m = rows();
    Matrix out(m, end - first);
    auto top = std::move(layers.back());
    layers.pop_back();
    while (true) {
      for (int i = 0; i < m; i++)
        copy(top.L.a[i].begin() + top.prev, top.L.a[i].end(),
             out.a[i].begin() + (top.begin - first));
      if (layers.empty())
        break;
      auto &left = layers.back();
      assert(top.prev == left.L.rows() && top.begin == left.end());
      Matrix product(m, left.L.n);
      add_product(product, top.L, 0, left.L, 0);
      top = {left.begin, left.prev, std::move(product)};
      layers.pop_back();
    }
    assert(!top.prev && top.begin == first);
    layers.push_back({first, 0, std::move(out)});
  }
  void append(int begin, Matrix next) {
    int depth = rows();
    assert(begin == (layers.empty() ? first : layers.back().end()));
    layers.push_back({begin, depth, std::move(next)});
    if (size_t(rows()) * (layers.back().end() - first) <= 210000000)
      merge();
  }
};

#include "crossed.hpp"

struct Stream {
  int h, dist, got = 0, total = 0;
  Dims all;
  map<Shape, int> start;
  vector<Basis> bases;
  History K;
  Stream(int h, int d) : h(h), dist(d) {
    low = 1;
    high = 12;
    all = dims(5, d, h == 8);
  }
  Stream *one = nullptr;
  void connect(Stream &single) {
    assert(h == 8 && dist == 2 && single.h == 8 && single.dist == 1);
    assert(single.K.rows() == 64 && single.K.first == 0 &&
           single.total == 189543 && single.got == 129196);
    single.K.merge();
    one = &single;
  }
  void initial() {
    assert(one && K.layers.empty() && total == 0);
    int n = one->K.rows();
    Matrix identity(n, n);
    for (int j = 0; j < n; j++)
      identity.a[j][j] = 1;
    K.append(0, std::move(identity));
    total = n;
  }
  map<Shape, Restricted> cache;
  Matrix cross(const Shape &s, const Plans &actions, const vector<Waves> &waves,
               int d) {
    assert(one && s.r == 2);
    int n = waves.size();
    Matrix R(one->K.rows(), n);
    Shape target = s;
    // Always evaluate the full polarization of the fused slot.
    // The second marked slot can now be among ordinary source slots.
    target.r = 0;
    for (auto &b : one->bases) {
      Shape src = b;
      src.flag = -1;
      if (!actions.count(src))
        continue;
      Matrix X(b.cols.size(), n);
      Families cases;
      if (d < 0)
        cases[{-1, -1}] = actions.at(src);
      else
        cases = restrict_plan(s, actions.at(src), d);
      for (auto &[tag, seq] : cases) {
        auto [active, source] = tag;
        if (active != source)
          cache[b].enter(b, active, source);
        if (s.flag < 0 || s.flag == 2)
          diff(b, target, seq, X, 0, 0, n, waves);
        else
          for (int z = 1; z >= (s.flag == 1 ? -1 : 1); z -= 2) {
            auto terms = seq;
            auto v = waves;
            for (auto &w : v)
              w = shifted(s, w, z);
            if (s.flag == 1)
              for (auto &t : terms)
                t.s = md(t.s * z * inv(2));
            diff(b, target, terms, X, 0, 0, n, v);
          }
        if (active != source)
          cache[b].leave(b, active, source);
      }
      add_product(R, one->K.layers.front().L, one->start.at(b), X, 0);
    }
    return R;
  }

  map<Shape, vector<Shape>> earlier;
  void push(Group g, bool layoutOnly = false) {
    if (one) {
      assert(!g.cut && K.first == 0 && K.rows() && g.keep);
      assert(K.layers.front().begin == 0 && K.layers.front().prev == 0);
    }
    if (g.cut)
      K.clear(total);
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
        Shape unmarked = s;
        unmarked.flag = -1;
        if (h == 7 ? !g.match(s) : !required.count(unmarked))
          continue;
        if (s.flag > g.flag && group(s) == g.tag)
          continue;
        for (auto &test : earlier[unmarked]) {
          // An omitted flagged source must vanish on the previous probes.
          assert(h == 8 && test.flag >= 0 && s.flag > test.flag &&
                 group(s) == group(test));
        }
        start[s] = total;
        if (layoutOnly)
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
    for (auto &[test, num] : tests)
      for (auto &[src, p] : plans(test))
        earlier[src].push_back(test);
    if (layoutOnly)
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
        cache.clear();
        auto p = plans(s);
        auto plan1 = one ? crossed(s) : Plans{};
        for (int t = 0; t < num; t += TILE) {
          int len = min(TILE, num - t);
          vector<Waves> waves(len);
          for (auto &w : waves)
            w = sample(s);
          Matrix side(0, len);
          if (one) {
            int d = 0;
            int ones = count_if(s.x.begin(), s.x.begin() + s.l(),
                                [](int j) { return j == 1; });
            if (ones < 5) {
              bool vary = (t / TILE) % 4 == 1;
              if (vary == (ones >= 4))
                d = s.l() - 1;
            }
            if (g.name() == "6to8" || g.name() == "14")
              d = -1;
            if (d >= 0)
              for (auto &w : waves)
                singleton(w, s, d);
            side = cross(s, plan1, waves, d);
          }
          Matrix reduced(0, len);
          auto apply = [&](const Layer *layer, Matrix &partial) {
            for (auto &b : bases) {
              Shape src = b;
              src.flag = -1;
              if (!p.count(src))
                continue;
              int off = start.at(b);
              if (layer ? (off < layer->begin || off >= layer->end())
                        : off < before)
                continue;
              Matrix x(b.cols.size(), len);
              if (s.r == 2 && s.flag == 1 && b.flag == 1)
                diff(b, s, p.at(src), x, 0, 0, len, waves, true);
              else if (s.flag < 0 || s.flag == 2 || (s.r == 1 && s.flag == 1))
                diff(b, s, p.at(src), x, 0, 0, len, waves);
              else
                for (int z = 1; z >= (s.flag == 1 ? -1 : 1); z -= 2) {
                  auto terms = p.at(src);
                  auto v = waves;
                  for (auto &w : v)
                    w = shifted(s, w, z);
                  if (s.flag == 1)
                    for (auto &t : terms)
                      t.s = md(t.s * z * inv(2));
                  diff(b, s, terms, x, 0, 0, len, v);
                }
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
            else if (one) {
              assert(layer.begin == 0);
              add_product(partial, layer.L, 0, side, 0);
            }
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
      cache.clear();
      assert(cursor == cols);
      rk = T.rank(g.keep ? &next : nullptr).size();
    }
    got += rk;
    cout << "h " << h << " r " << dist << " group " << g.name() << " fresh "
         << fresh << " rank " << rk << " cumulative " << got << endl;
    K.append(before, std::move(next));
    cerr << "rank " << g.name() << " " << timer() << endl;
  }
};
