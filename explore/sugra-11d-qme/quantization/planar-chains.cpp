// Restrict the relative boundary to chains containing both translations.
#include <cfenv>
#define main original_relative_evaluator
#include "../further-twist/coherence/translations/ranks.cpp"
#undef main
#include <cmath>
#include <limits>
#include <stdexcept>
constexpr int P = 251;
#define check(x)                                                               \
  do {                                                                         \
    if (!(x))                                                                  \
      throw runtime_error(string("check failed ") + #x + " at " +              \
                          to_string(__LINE__));                                \
  } while (false)
int md(int64_t x) { return (x % P + P) % P; }
int inv(int x) {
  int y = 1;
  check(x);
  for (int p = P - 2; p; p /= 2, x = md(x * x))
    if (p % 2)
      y = md(x * y);
  return y;
}
using V = vector<int>;
using Real = float;
using Array = vector<Real>;
int center(int x) {
  int y = md(x);
  return y > P / 2 ? y - P : y;
}
inline Real reduce(Real x) { return x - std::nearbyint(x * (1.0f / P)) * P; }
#ifdef __APPLE__
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#else
#include <cblas.h>
#endif
static_assert(numeric_limits<float>::is_iec559 &&
              numeric_limits<float>::digits == 24);
constexpr int width = 192;
static_assert(P == 251 && (width + 1) * 125 * 125 < 4194304);
// Reduce a block of at most 192 pivot rows, then apply the same
// column operations to successive blocks of test rows.
struct Panel {
  V idx; // pivot positions in the current width
  V keep;
  vector<int8_t> coeff;
  void apply(Array &X, int rows, int n, Array &buf, Array &L, Array &R) const {
    int r = idx.size(), t = keep.size();
    if (!rows)
      return;
    if (!t) {
      X.clear();
      return;
    }
    check(t < 100001 && r <= width && r + t == n &&
          X.size() == size_t(rows) * n);
    buf.resize(size_t(rows) * t);
    L.resize(rows * r);
    R.resize(r * t);
    for (int i = 0; i < rows; i++) {
      auto v = X.data() + size_t(i) * n;
      for (int j = 0; j < r; j++)
        L[i * r + j] = v[idx[j]];
      for (int j = 0; j < t; j++)
        buf[i * t + j] = v[keep[j]];
    }
    for (int i = 0; i < r * t; i++)
      R[i] = coeff[i];
    cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, rows, t, r, -1,
                L.data(), r, R.data(), t, 1, buf.data(), t);
    for (Real &v : buf)
      v = reduce(v);
    X.swap(buf);
  }
  int build(Array const &X, int rows, int n) {
    int take = min(rows, width);
    Array tmp(size_t(take) * n);
    V used(n, 0);
    for (int i = 0; i < take; i++) {
      auto v = tmp.data() + idx.size() * n;
      copy_n(X.data() + size_t(i) * n, n, v);
      for (int j = 0; j < int(idx.size()); j++) {
        auto old = tmp.data() + size_t(j) * n;
        Real a = reduce(v[idx[j]]);
        if (a)
          for (int k = 0; k < n; k++)
            v[k] -= a * old[k];
      }
      int pivot = 0;
      while (pivot < n && !reduce(v[pivot]))
        pivot++;
      if (pivot == n)
        continue;
      check(!used[pivot]);
      used[pivot] = 1;
      Real a = center(inv(md(int(reduce(v[pivot])))));
      for (int k = 0; k < n; k++)
        v[k] = reduce(reduce(v[k]) * a);
      check(v[pivot] == 1);
      idx.push_back(pivot);
    }
    int r = idx.size();
    if (!r)
      return take;
    for (int i = r - 1; i >= 0; i--) {
      auto v = tmp.data() + size_t(i) * n;
      for (int j = r - 1; j > i; j--) {
        auto old = tmp.data() + size_t(j) * n;
        Real a = reduce(v[idx[j]]);
        if (a)
          for (int k = 0; k < n; k++)
            v[k] -= a * old[k];
      }
      for (int k = 0; k < n; k++)
        v[k] = reduce(v[k]);
      for (int j = 0; j < r; j++)
        check(v[idx[j]] == (i == j));
    }
    for (int k = 0; k < n; k++)
      if (!used[k])
        keep.push_back(k);
    coeff.reserve(size_t(r) * keep.size());
    for (int i = 0; i < r; i++)
      for (int k : keep)
        coeff.push_back(int8_t(tmp[i * n + k]));
    return take;
  }
};

struct Stream {
  int rank = 0, count = 0, n0;
  vector<Panel> panels;
  Array X, Y, L, R;
  Stream(int n) : n0(n) {}
  void flush() {
    int n = n0, rows = count;
    if (!rows)
      return;
    for (auto &p : panels) {
      p.apply(X, rows, n, Y, L, R);
      n = p.keep.size();
    }
    while (rows > 0 && n > 0) {
      Panel p;
      int take = p.build(X, rows, n);
      rows -= take;
      X.erase(X.begin(), X.begin() + size_t(take) * n);
      if (!p.idx.empty()) {
        rank += int(p.idx.size());
        p.apply(X, rows, n, Y, L, R);
        n = p.keep.size();
        panels.push_back(std::move(p));
      }
    }
    count = 0;
    X.clear();
  }
  void add(uint32_t const *row) {
    if (rank == n0)
      return;
    size_t n = X.size();
    X.resize(n + n0);
    for (int i = 0; i < n0; i++)
      X[n + i] = center(row[i]);
    if (++count == 768)
      flush();
  }
};
void calculate(int r, int n) {
  Chains source(r, n), target(r, n - 1);
  int cols = 0;
  for (Block *block : source.ordered(false)) {
    auto &sh = block->sh;
    if (sh.degrees[1] != 1)
      continue;
    Evaluation eval(sh);
    for (auto &w : eval.basis())
      target.hit(cols++, sh.degrees, w);
  }
  Stream rank(cols);
  int rows_done = 0;
  for (Block *panel : target.ordered(true)) {
    if (panel->entries.empty())
      continue;
    auto &e = panel->entries;
    int dim = panel->sh.dim;
    Evaluation eval(panel->sh);
    sort(e.begin(), e.end(), [](auto &a, auto &b) { return a.word < b.word; });
    // Limit temporary storage in a large isotypic block.
    check(0 < cols && cols <= 100000);
    int step = 30000000 / cols;
    for (int first = 0; first < dim; first += step) {
      int end = min(first + step, dim);
      const Byte *values = nullptr;
      Word last{};
      vector<uint32_t> rows(size_t(end - first) * cols);
      for (auto &t : e) {
        if (!values || last != t.word) {
          last = t.word;
          values = eval(last);
        }
        int c = red(t.coeff);
        for (int i = first; i < end; i++)
          if (values[i])
            rows[size_t(i - first) * cols + t.source] += c * values[i];
      }
      for (int i = first; i < end; i++)
        rank.add(rows.data() + size_t(i - first) * cols);
    }
    if (cols >= 30000 && (rows_done + dim) / 10000 != rows_done / 10000)
      cerr << "weight " << r << " degree " << n << " rows " << rows_done + dim
           << " pivots " << rank.rank << endl;
    rows_done += dim;
    vector<Entry>().swap(e);
  }
  rank.flush();
  cout << "weight " << r << " degree " << n << " columns " << cols << " rows "
       << rows_done << " rank " << rank.rank << endl;
}
int main(int argc, char **argv) {
  check(std::fegetround() == FE_TONEAREST);
  if (argc != 3)
    return 1;
  int r = stoi(argv[1]), n = stoi(argv[2]);
  check(r >= 2 && r <= 32 && r % 2 == 0 && n >= 4 && n <= 18);
  check(prime == P && translations == 2);
  tables();
  calculate(r, n);
  return 0;
}
