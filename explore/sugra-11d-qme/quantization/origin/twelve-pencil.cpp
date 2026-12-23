// Graded normal minors, with the double root evaluated on the full Kostant
// section.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef NDEBUG
#error "Keep assertions enabled."
#endif
using namespace std;
constexpr int p = 251;
using Byte = uint8_t;
struct Entry {
  int i;
  Byte c;
};
using Col = vector<Entry>;
using Mat = vector<Col>;
int inv[p];
void read(Col &x) {
  int d;
  cin >> d;
  assert(d >= 0);
  x.reserve(d);
  while (d--) {
    int i, c;
    cin >> i >> c;
    assert(i >= 0 && 0 < c && c < p);
    x.push_back({i, Byte(c)});
  }
}
struct Block {
  int m, q, n, r, start;
};
// Within a length and a fixed multiset of binary degrees, charges are
// consecutive.
struct Eigenspace {
  vector<Block> blocks;
  vector<int> grade;
  Mat e, f, up, diag, down, a;
  int size, dim;
  void input(int n, int j, bool src) {
    int count;
    cin >> count >> size >> dim;
    e.resize(size);
    grade.resize(size);
    if (src) {
      f.resize(size);
      up.resize(size);
      diag.resize(size);
      down.resize(size);
      a.resize(size);
    }
    int offset = 0;
    while (count--) {
      Block b;
      cin >> b.m >> b.q >> b.n >> b.r;
      b.start = offset;
      blocks.push_back(b);
      for (int i = offset; i < offset + b.n; i++) {
        grade[i] = b.m + b.q - j;
        if (n == 2 && b.q >= 0)
          read(e[i]);
        if (!src)
          continue;
        if (n == 2) {
          read(up[i]);
          if (b.q < 0)
            continue;
          read(f[i]);
          if (b.q > 0)
            read(down[i]);
        }
        read(diag[i]);
        read(a[i]);
      }
      offset += b.n;
    }
    assert(cin && offset == size);
  }
};
struct Pivot {
  Col s;
  vector<Byte> d;
  int stop = 0;
  void set(const vector<uint32_t> &x, int i, int last, int v) {
    stop = last + 1;
    int k = 0;
    for (int j = i + 1; j <= last; j++)
      k += bool(x[j] % p);
    if (8 * k > last - i) {
      d.resize(last - i);
      for (int j = i + 1; j <= last; j++)
        d[j - i - 1] = Byte(x[j] % p * inv[v] % p);
    } else {
      s.reserve(k);
      for (int j = i + 1; j <= last; j++)
        if (x[j] % p)
          s.push_back({j, Byte(x[j] % p * inv[v] % p)});
    }
  }
  void apply(vector<uint32_t> &x, int i, uint32_t v) const {
    if (d.empty()) {
      for (auto y : s)
        x[y.i] += v * y.c;
    } else {
      auto *__restrict dest = x.data() + i + 1;
      const auto *__restrict a = d.data();
      for (size_t j = 0; j < d.size(); j++)
        dest[j] += v * a[j];
    }
  }
};
struct Workspace {
  vector<uint32_t> x;
  vector<int> seen;
  explicit Workspace(int n) : x(n) {}
  void add(const Mat &m, const Col &y, int factor = 1) {
    for (auto t : y) {
      uint32_t v = t.c * factor % p;
      if (!v)
        continue;
      for (auto z : m[t.i]) {
        if (!x[z.i])
          seen.push_back(z.i);
        assert(x[z.i] <= UINT32_MAX - v * z.c);
        x[z.i] += v * z.c;
      }
    }
  }
  Col take() {
    Col y;
    y.reserve(seen.size());
    for (int i : seen) {
      if (x[i] % p)
        y.push_back({i, Byte(x[i] % p)});
      x[i] = 0;
    }
    seen.clear();
    return y;
  }
};
// For each raising matrix choose independent columns. A dependent column
// gives a unit coordinate on the highest space, and one kernel vector when
// the running operations on source columns are retained.
template <typename Callback>
void highest(Eigenspace &s, bool retain, Callback emit) {
  int total = 0;
  for (auto b : s.blocks) {
    if (b.q < 0)
      continue;
    assert(b.n >= b.r);
    int nr = b.r, nc = b.n;
    const int width = nr + (retain ? nc : 0);
    vector<Pivot> piv(nr);
    vector<uint32_t> x(width);
    int rank = 0;
    assert((uint64_t(width) + 2) * (p - 1) * (p - 1) < (uint64_t(1) << 32));
    for (int id = 0; id < nc; id++) {
      int k = id + b.start;
      fill(x.begin(), x.end(), 0);
      for (auto e : s.e[k]) {
        int pos = nr - 1 - (e.i - b.start - nc);
        assert(pos >= 0 && pos < nr && !x[pos]);
        x[pos] = e.c;
      }
      if (retain)
        x[nr + id] = 1;
      bool fresh = false;
      for (int i = 0; i < nr; i++) {
        int v = x[i] % p;
        if (!v)
          continue;
        if (!piv[i].stop) {
          piv[i].set(x, i, retain ? nr + id : nr - 1, v);
          rank++;
          fresh = true;
          break;
        }
        piv[i].apply(x, i, p - v);
      }
      if (!fresh) {
        Col y;
        if (retain)
          for (int j = 0; j <= id; j++)
            if (x[nr + j] % p)
              y.push_back({b.start + j, Byte(x[nr + j] % p)});
        emit(k, b.q, y);
        total++;
      }
    }
    assert(rank == nr);
  }
  assert(total == s.dim);
}
struct Column {
  int grade;
  Col x;
};
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  for (int i = 1; i < p; i++)
    for (int j = 1; j < p; j++)
      if (i * j % p == 1)
        inv[i] = j;
  int n, r, h, goal;
  while (cin >> n >> r >> h >> goal) {
    Eigenspace t, s;
    t.input(n, h + 1, false);
    s.input(n, h, true);
    vector<int> rows;
    highest(t, false, [&](int k, int, const Col &) { rows.push_back(k); });
    stable_sort(rows.begin(), rows.end(),
                [&](int i, int j) { return t.grade[i] > t.grade[j]; });
    vector<int> id(t.size, -1);
    for (int i = 0; i < t.dim; i++)
      id[rows[i]] = i;
    vector<Column> matrix;
    Workspace source(s.size), target(t.size), verify(t.size);
    highest(s, true, [&](int k, int q, const Col &x) {
      // The bracket preserves the highest weight. On the double-root
      // section the linear part has only the q+1 and q-1 components.
      // Evaluate their polynomial coefficients at u=1.
      target.add(s.a, x);
      if (n == 2) {
        target.add(s.up, x);
        if (q) {
          assert(q > 0 && 2 * q + 1 < p);
          source.add(s.f, x);
          Col y = source.take();
          source.add(s.f, y);
          Col z = source.take();
          target.add(s.down, x, 2 * q * inv[2 * q + 1] % p);
          target.add(s.diag, y, inv[2 * q + 1]);
          target.add(s.up, z, p - inv[(2 * q - 1) * (2 * q + 1) % p]);
        }
      } else
        target.add(s.diag, x);
      Col all = target.take(), out;
      verify.add(t.e, all);
      assert(verify.take().empty());
      for (auto v : all)
        if (id[v.i] >= 0) {
          int deg = s.grade[k] - t.grade[v.i];
          assert(deg == 0 || deg == (n == 2 ? 2 : 1));
          out.push_back({id[v.i], v.c});
        }
      if (!out.empty()) {
        sort(out.begin(), out.end(), [](auto x, auto y) { return x.i < y.i; });
        matrix.push_back({s.grade[k], std::move(out)});
      }
    });
    t.e.clear();
    s.e.clear();
    s.a.clear();
    s.f.clear();
    s.up.clear();
    s.down.clear();
    s.diag.clear();
    // Order by increasing source grade, with highest target grade
    // first in every column. Every retained maximal minor specializes
    // to a unit at parameter one, times the recorded monomial.
    stable_sort(matrix.begin(), matrix.end(),
                [](const Column &x, const Column &y) {
                  return x.grade != y.grade ? x.grade < y.grade
                                            : x.x.size() < y.x.size();
                });
    vector<Pivot> pivots(t.dim);
    vector<uint32_t> x(t.dim);

    int rank = 0, total = 0;
    vector<int> grades;
    assert((uint64_t(t.dim) + 2) * (p - 1) * (p - 1) < (uint64_t(1) << 32));
    for (auto &col : matrix) {
      fill(x.begin(), x.end(), 0);
      for (auto y : col.x)
        x[y.i] = y.c;
      int last = col.x.back().i;
      for (int i = col.x.front().i; i <= last; i++) {
        if (!x[i])
          continue;
        int v = x[i] % p;
        if (!v)
          continue;
        if (!pivots[i].stop) {
          while (last > i && !(x[last] % p))
            last--;
          pivots[i].set(x, i, last, v);
          rank++;
          int z = col.grade - t.grade[rows[i]];
          assert(z >= 0 && z % (n == 2 ? 2 : 1) == 0);
          z /= n == 2 ? 2 : 1;
          total += z;
          for (int j = 0; j < z; j++)
            grades.push_back(t.grade[rows[i]] + j * (n == 2 ? 2 : 1));
          break;
        }
        last = max(last, pivots[i].stop - 1);
        pivots[i].apply(x, i, p - v);
      }
    }
    cout << "N R h " << n << " " << r << " " << h << " dimensions " << s.dim
         << " " << t.dim << " generic " << goal << " rank " << rank
         << " possible target grades";
    sort(grades.begin(), grades.end());
    for (int g : grades)
      cout << " " << g;
    cout << " valuation " << total;
    cout << endl;
    assert(rank == goal);
  }
}
