#pragma once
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
  bool match(const Shape &g) const {
    return weight(g) >= lo && weight(g) <= hi &&
           (tag == "-" || group(g) == tag);
  }
  string name() const {
    return tag == "-" ? to_string(lo) + "to" + to_string(hi) : tag;
  }
};
void add_product(Matrix &out, const Matrix &left, int off, const Matrix &right,
                 int dest) {
  int m = left.rows(), n = right.n, u = right.rows();
  assert(out.rows() == m && out.n >= dest + n && left.n >= off + u);
  constexpr int chunk = 8192;
  static_assert(chunk * (P - 1) * (P - 1) < (1 << 24));
  vector<float> block(m * n);
  for (int t = 0; t < u; t += chunk) {
    int z = min(chunk, u - t);
    vector<float> A(m * z), B(z * n);
    for (int i = 0; i < m; i++)
      for (int j = 0; j < z; j++)
        A[i * z + j] = left.a[i][off + t + j];
    for (int i = 0; i < z; i++)
      for (int j = 0; j < n; j++)
        B[i * n + j] = right.a[i + t][j];
    cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, n, z, 1, A.data(),
                z, B.data(), n, 0, block.data(), n);
    for (int i = 0; i < m; i++)
      for (int j = 0; j < n; j++) {
        auto &v = out.a[i][dest + j];
        v = md(v + int(block[i * n + j]));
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
struct Stream {
  int h, dist, got = 0, total = 0;
  Dims all;
  map<Shape, int> start;
  vector<Basis> bases;
  Matrix K{0, 0};
  Stream(int h, int d, int degree = 6) : h(h), dist(d) {
    low = 1;
    high = 12;
    all = dims(degree, d);
  }
  void push(Group g) {
    int before = total;
    int cnt = 0;
    Dims tests;
    for (auto [s, n] : all)
      if (g.match(s)) {
        if (s.h() == h) {
          start[s] = total;
          bases.emplace_back(s);
          Basis &b = bases.back();
          b.build(n);
          total += b.cols.size();
        }
        if (s.h() == h + 1) {
          cnt += n;
          tests[s] = n;
        }
      }
    int fresh = total - before;
    int rows = K.rows() + fresh;
    int cols = 0;
    for (auto &[s, n] : tests) {
      if (g.limit == -1) {
        assert(h == 8 && dist == 2 && g.lo == 3);
        n = s.x[s.l() - 1] == 3 ? 10108 : 20108;
      } else if (g.limit == -2) {
        assert(h == 8 && dist == 2 && g.lo == 2);
        n = min(n + 8, n * 53 / 100 + 256);
      } else if (g.limit > 0)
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
          for (auto &w : waves)
            w = sample(s);
          Matrix reduced(K.rows(), len);
          for (auto &b : bases)
            if (p.count(b)) {
              Matrix x(b.cols.size(), len);
              diff(b, s, p.at(b), x, 0, 0, len, waves);
              int off = start.at(b);
              if (off < before)
                add_product(reduced, K, off, x, 0);
              else
                for (int i = 0; i < x.rows(); i++)
                  for (int j = 0; j < len; j++)
                    T.a[cursor + t + j][K.rows() + off - before + i] =
                        x.a[i][j];
            }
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
    cout << "h " << h << " r " << dist << " group " << g.name() << " fresh "
         << fresh << " rank " << rk << " cumulative " << got << endl;
    K = propagate(K, next, fresh);
    cerr << "rank " << g.name() << " " << timer() << endl;
  }
};
