#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <map>
#include <unordered_map>
#include <vector>

using namespace std;
using Tri = array<int, 3>;
using Index = array<int, 8>;
struct Field {
  Tri w, v;
  int s;
};
vector<Field> fields;
map<Tri, vector<int>> fid;
#ifdef NDEBUG
#error Enable assertions
#endif
#ifndef PRIME
#define PRIME 1009
#endif
constexpr int P = PRIME;
static_assert(P == 1009 || P == 1013);
int inv[1100];
inline int red(int n) {
  int x = n % P;
  return x < 0 ? x + P : x;
}
inline Tri shift(Tri w, int i, int j) {
  ++w[i];
  if (j >= 0)
    --w[j];
  return w;
}
// Taylor monomials in the divergence-free basis. Field numbers 0..10
// are the three constants and the eight linear fields.
void init() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1) {
        inv[i] = j;
        break;
      }
  for (int m = 0; m <= 9; m++)
    for (int i = -1; i <= m; i++)
      for (int j = -1; j <= m - i; j++) {
        Tri w{i, j, m - 1 - i - j};
        int z = -1;
        for (int k = 0; k < 3; k++)
          if (w[k] < 0)
            z = z == -1 ? k : -2;
        if (z == -2)
          continue;
        for (int v = 0; v < 3; v++)
          if (z < 0 ? v != 2 : v == z) {
            Tri x{};
            x[v] = 1;
            if (z < 0)
              x[2] = red(-(w[v] + 1) * inv[w[2] + 1]);
            fid[w].push_back(int(fields.size()));
            fields.push_back({w, x, m - 1});
          }
      }
  assert(fields.size() < 512);
}
template <class F> void split(Tri w, Tri b, F fn) {
  auto it = fid.find(w);
  if (it == fid.end()) {
    assert(red(b[0]) == 0 && red(b[1]) == 0 && red(b[2]) == 0);
    return;
  }
  for (int k = 0; k < int(it->second.size()); k++) {
    int j = it->second[k];
    int b0 =
        it->second.size() == 1 ? find(w.begin(), w.end(), -1) - w.begin() : k;
    if (int x = red(b[b0]))
      fn(j, x);
  }
}
template <class F> void bracket(int i, int j, F fn) {
  const auto &x = fields[i], &y = fields[j];
  int u = 0, v = 0;
  Tri w, b;
  for (int k = 0; k < 3; k++) {
    u += x.v[k] * y.w[k];
    v += y.v[k] * x.w[k];
    w[k] = x.w[k] + y.w[k];
  }
  for (int k = 0; k < 3; k++)
    b[k] = u * y.v[k] - v * x.v[k];
  split(w, b, fn);
}
using Row = vector<pair<int, int>>;
struct Pivot {
  int row, p, scale;
  Row act;
};
// Sparse monotone set of previous pivot numbers. Every pivot can
// involve later pivots only, so reducing in order needs a single visit.
struct Waiting {
  vector<uint64_t> low, mid, top;
  uint64_t tail = 0;
  Waiting(int n)
      : low((n + 63) / 64), mid((n + 4095) / 4096), top((n + 262143) / 262144) {
    assert(top.size() <= 64);
  }
  void put(int x) {
    int i = x >> 6, j = i >> 6, k = j >> 6;
    low[i] |= 1ULL << (x & 63);
    mid[j] |= 1ULL << (i & 63);
    top[k] |= 1ULL << (j & 63);
    tail |= 1ULL << k;
  }
  int pop() {
    int k = __builtin_ctzll(tail), j = (k << 6) + __builtin_ctzll(top[k]);
    int i = (j << 6) + __builtin_ctzll(mid[j]),
        x = (i << 6) + __builtin_ctzll(low[i]);
    if ((low[i] &= low[i] - 1) == 0 && (mid[j] &= mid[j] - 1) == 0 &&
        (top[k] &= top[k] - 1) == 0)
      tail &= tail - 1;
    return x;
  }
  void clear() {
    while (tail)
      pop();
  }
};
// Sparse elimination records the pivot operations. A discarded
// expensive row contributes nothing to the lower bound.
struct Rank {
  vector<Pivot> log;
  Row temp;
  vector<int> stamp, live, occ, pri;
  vector<int> index;
  Waiting delay;
  int n;
  vector<Row> piv;
  vector<int> mask, dens;
  int count = 0;
  Rank(int n)
      : stamp(n), occ(n), pri(n), delay(n), n(n), piv(n), mask(n), dens(n) {}
  int add(Row &r, int cutoff, int row = -1) {
    temp.clear();
    live.clear();
    delay.clear();
    auto term = [&](int i, int v) {
      if (mask[i] == 0) {
        mask[i] = 1;
        live.push_back(i);
        if (stamp[i]) {
          delay.put(stamp[i] - 1);
        }
      }
      dens[i] = red(dens[i] + v);
    };
    for (auto [i, v] : r)
      term(i, v);
    int p = -1;
    uint64_t work = 0;
    while (delay.tail) {
      int i = index[delay.pop()], x = dens[i];
      if (!x || piv[i].empty())
        continue;
      dens[i] = 0;
      if (row >= 0)
        temp.emplace_back(i, x);
      for (auto [k, c] : piv[i])
        if (k != i) {

          term(k, -c * x);
        }
      work += piv[i].size();
      if (work > uint64_t(cutoff) * 250) {
        p = -2;
        break;
      }
    }
    if (p != -2) {
      int d = 0;
      for (int i : live)
        if (dens[i]) {
          assert(piv[i].empty());
          d++;
          if (p < 0 || pri[i] > pri[p] ||
              (pri[i] == pri[p] &&
               (occ[i] < occ[p] || (occ[i] == occ[p] && i > p))))
            p = i;
        }
      if (d > cutoff)
        p = -2;
      if (p >= 0) {
        stamp[p] = ++count;
        index.push_back(p);
        int c = inv[dens[p]];
        piv[p].reserve(d);
        if (row >= 0)
          log.push_back({row, p, c, temp});
        for (int i : live)
          if (dens[i])
            piv[p].push_back({i, red(c * dens[i])});
      }
    }
    for (int i : live)
      mask[i] = dens[i] = 0;
    return p;
  }
};
void clean(Row &r) {
  sort(r.begin(), r.end());
  int j = 0;
  for (auto [i, v] : r) {
    if (j && r[j - 1].first == i) {
      int q = red(r[j - 1].second + v);
      if (q)
        r[j - 1].second = q;
      else
        --j;
    } else
      r[j++] = {i, v};
  }
  r.resize(j);
}
#include <fstream>
#include <memory>
#include <numeric>
#include <queue>
#include <string>
using namespace std;

int wt(Tri a) { return a[0] + a[1] + a[2]; }
Tri lessw(Tri a, Tri b) {
  for (int i = 0; i < 3; i++)
    a[i] -= b[i];
  return a;
}
int canon(Index &x, int h) {
  int sign = 1;
  for (int j = 1; j < h; j++) {
    for (int k = j; k > 0; k--) {
      if (x[k] == x[k - 1])
        return 0;
      if (x[k] > x[k - 1])
        break;
      sign = -sign;
      swap(x[k], x[k - 1]);
    }
  }
  return sign;
}
uint64_t key(const Index &x, int n) {
  uint64_t z = 0;
  assert(n <= 7);
  for (int j = 0; j < n; j++)
    z = (z << 9) + x[j];
  return z;
}
struct Basis {
  int h, n;
  Tri w;
  vector<Index> vec;
  unordered_map<uint64_t, int> at;
  int size() const { return vec.size(); }
  void rec(Index &x, int i, Tri z) {
    if (i == h) {
      for (int a = 0; a < int(fields.size()) && fields[a].s <= wt(z) + 1; ++a) {
        x[i] = a;
        auto it = fid.find(lessw(z, fields[a].w));
        if (it == fid.end())
          continue;
        for (int b : it->second) {
          x[i + 1] = b;
          vec.push_back(x);
        }
      }
      return;
    }
    int left = h - i - 1, s = wt(z), first = i ? x[i - 1] + 1 : 11;
    for (int k = first;
         k < int(fields.size()) && fields[k].s * (left + 1) <= s + 2; ++k) {
      Tri v = lessw(z, fields[k].w);
      if (v[0] < -(left + 2) || v[1] < -(left + 2) || v[2] < -(left + 2))
        continue;
      if (v[0] > wt(v) + left + 2)
        continue;
      x[i] = k;
      rec(x, i + 1, v);
    }
  }
  Basis(int h, Tri w, bool mapped = true) : h(h), n(h + 2), w(w) {
    Index x{};
    rec(x, 0, w);
    if (mapped) {
      at.reserve(vec.size());
      for (int i = 0; i < size(); i++)
        at.emplace(key(vec[i], n), i);
      assert(at.size() == vec.size());
    }
  }
  int find(const Index &x) const {
    auto it = at.find(key(x, n));
    assert(it != at.end());
    return it->second;
  }
};
Row boundary(const Index &x, const Basis &out) {
  const int h = out.h, n = out.n;
  Row r;
  for (int i = 0; i <= h; i++) {
    Index y{};
    for (int k = 0; k < n; k++)
      y[k] = x[k + (k >= i)];
    for (int j = i + 1; j <= n; j++)
      bracket(x[i], x[j], [&](int d, int a) {
        Index z = y;
        z[j - 1] = d;
        if (int sign = canon(z, h))
          r.emplace_back(out.find(z), red(a * sign * (i % 2 ? 1 : -1)));
      });
  }
  clean(r);
  return r;
}
struct Matrix {
  int n, d;
  vector<int> buf;
  Matrix() : n(0), d(0) {}
  Matrix(int n, int d) : n(n), d(d), buf(int64_t(n) * d, 0) {}
  int *operator[](int i) { return buf.data() + int64_t(d) * i; }
  const int *operator[](int i) const { return buf.data() + int64_t(d) * i; }
};
inline void scale(int *dst, int d, int a = 1) {
  for (int j = 0; j < d; j++)
    dst[j] = red(red(dst[j]) * a);
}
inline void axpy(int *__restrict dst, int d, int a, const int *__restrict src) {
  for (int j = 0; j < d; j++)
    dst[j] += a * src[j];
}
void dotrow(int *dst, const Matrix &M, const Row &r, int sign = 1) {
  int i = 0;
  for (auto [k, v] : r) {
    axpy(dst, M.d, sign * v, M[k]);
    if (++i == 1024) {
      scale(dst, M.d);
      i = 0;
    }
  }
  scale(dst, M.d);
}
struct Factor {
  Rank piv;
  vector<Row> rows;
  vector<int> skip;
  int n, dim;
  vector<int> freeidx;
  Factor(const Basis &B, const Basis &Y, vector<int> deleted = {},
         bool doLog = true)
      : piv(B.size()), skip(std::move(deleted)), n(B.size()) {
    if (skip.empty())
      skip.resize(n);
    rows.reserve(Y.size());
    for (int i = 0; i < B.size(); i++)
      piv.pri[i] = -fields[B.vec[i][B.h]].s;
    vector<pair<pair<int, int>, int>> by;
    for (int i = 0; i < Y.size(); i++) {
      const auto &y = Y.vec[i];
      Row r = boundary(y, B);
      r.erase(remove_if(r.begin(), r.end(),
                        [&](auto &kv) { return skip[kv.first]; }),
              r.end());
      for (auto [k, v] : r)
        piv.occ[k]++;
      if (!r.empty())
        by.push_back({{-fields[y[Y.h]].s, int(r.size())}, i});
      rows.emplace_back(std::move(r));
    }
    sort(by.begin(), by.end());
    vector<int> todo;
    for (auto &v : by)
      todo.push_back(v.second);
    for (int cap : {96, 480, 1800, 6000, 12000000}) {
      vector<int> nf;
      for (auto i : todo) {
        int k = piv.add(rows[i], cap, doLog ? i : -1);
        if (k == -2)
          nf.push_back(i);
        if (k >= 0 && !doLog)
          piv.log.push_back({i, k, 0, {}});
      }
      todo.swap(nf);
      if (todo.empty())
        break;
    }
    assert(todo.empty());
    for (int i = 0; i < n; i++)
      if (!skip[i] && !piv.stamp[i])
        freeidx.push_back(i);
    dim = freeidx.size();
  }
  vector<int> rowmask() const {
    vector<int> m(rows.size());
    for (const auto &v : piv.log)
      m[v.row] = 1;
    return m;
  }
  Matrix solve(const Matrix &rhs, bool free = false) {
    int d = rhs.d + (free ? dim : 0);
    Matrix out(n, d);
    if (free)
      for (int j = 0; j < dim; ++j)
        out[freeidx[j]][rhs.d + j] = 1;
    if (rhs.d)
      for (const auto &t : piv.log) {
        int *dst = out[t.p];
        copy_n(rhs[t.row], rhs.d, dst);
        dotrow(dst, out, t.act, -1);
        scale(dst, d, t.scale);
      }
    for (auto it = piv.log.rbegin(); it != piv.log.rend(); ++it) {
      int i = it->p, k = 0;
      for (auto [j, v] : piv.piv[i])
        if (i != j) {
          axpy(out[i], d, -v, out[j]);
          if (++k == 1024) {
            scale(out[i], d);
            k = 0;
          }
        }
      scale(out[i], d);
    }
    return out;
  }
};
struct Block {
  Tri w;
  Basis b, y;
  int low;
  unique_ptr<Factor> upper;
  Block(Tri w, int h = 4) : w(w), b(h, w), y(h + 1, w, false) {
    vector<int> skipped;
    {
      Basis a(h - 1, w);
      Factor f(a, b, {}, false);
      low = f.piv.count;
      skipped = f.rowmask();
    }
    upper = make_unique<Factor>(b, y, std::move(skipped));
  }
  void print() {
    long sum = 0;
    for (auto &t : upper->piv.log)
      sum += t.act.size();
    printf("block %d %d %d %d %d %d %d %d %ld\n", w[0], w[1], w[2], b.size(),
           y.size(), low, upper->piv.count, upper->dim, sum);
    fflush(stdout);
  }
};
#include <filesystem>
#include <set>
using namespace std;
string dir;
struct Spot {
  int s, q, u, v;
  Tri weight() const {
    int p = 31 - s - q;
    return {9 + (u == 0) + (v == 0), 10 - p + (v == 1), 10 - q + (u == 2)};
  }
  string tag() const {
    return to_string(s) + "." + to_string(q) + "." + to_string(u) + "." +
           to_string(v);
  }
  auto operator<=>(const Spot &other) const = default;
};
template <class T> void readv(ifstream &f, T &x) {
  f.read((char *)&x, sizeof(x));
  assert(f);
}
template <class T> void writev(ofstream &f, const T &x) {
  f.write((const char *)&x, sizeof(x));
  assert(f);
}
int globalId = 0;
void save(const Spot &a, const Basis &b, const vector<int> &labels,
          const Matrix &Z) {
  ofstream f(dir + a.tag() + ".cache", ios::binary);
  assert(f);
  int empty = 0, N = 0;
  writev(f, empty);
  for (int i = 0; i < b.size(); i++) {
    int m = 0;
    for (int j = 0; j < Z.d; j++)
      m += Z[i][j] != 0;
    if (!m)
      continue;
    ++N;
    writev(f, key(b.vec[i], 6));
    writev(f, m);
    for (int j = 0; j < Z.d; j++)
      if (Z[i][j]) {
        writev(f, labels[j]);
        writev(f, Z[i][j]);
      }
  }
  f.seekp(0);
  writev(f, N);
}
struct Sources {
  map<Spot, unordered_map<uint64_t, Row>> M;
  vector<int> labels;
  void load(const Spot &a) {
    if (M.count(a))
      return;
    auto &F = M[a];
    ifstream f(dir + a.tag() + ".cache", ios::binary);
    if (!f)
      return;
    int n;
    readv(f, n);
    F.reserve(n);
    for (int i = 0; i < n; i++) {
      uint64_t k;
      int m;
      readv(f, k);
      readv(f, m);
      auto &r = F[k];
      r.resize(m);
      for (auto &[j, v] : r) {
        readv(f, j);
        readv(f, v);
      }
    }
  }
  void index() {
    set<int> zz;
    for (auto &[a, A] : M)
      for (auto &[k, r] : A)
        for (auto &[j, v] : r)
          zz.insert(j);
    labels.assign(zz.begin(), zz.end());
    map<int, int> order;
    for (int j = 0; j < int(labels.size()); j++)
      order[labels[j]] = j;
    for (auto &[a, A] : M)
      for (auto &[k, r] : A)
        for (auto &[j, v] : r)
          j = order[j];
  }
};
template <class F> void push(int k, int i, int j, F fn) {
  const auto &x = fields[k];
  Tri b;
  for (int t = 0; t < 3; t++)
    b[t] = (t == i ? x.v[j] : 0) - (x.w[i] + int(t == i)) * x.v[t];
  split(shift(x.w, j, i), b, fn);
}
struct Element {
  Index X;
  int u, v;
};
template <class F> void action(Element a, int i, int j, int omit, F fn) {
  if (omit != 1 && a.u == j)
    fn(Element{a.X, i, a.v}, 1);
  if (omit != 2 && a.v == j)
    fn(Element{a.X, a.u, i}, 1);
  for (int l = 0; l < 6; l++)
    push(a.X[l], i, j, [&](int b, int d) {
      Element n = a;
      n.X[l] = b;
      fn(n, d);
    });
}
template <class F> void cascade(Element a, int i, Tri y, int omit, F fn) {
  auto loop = [&](auto &&self, Element t, int idx, int mul) -> void {
    if (idx == 3) {
      mul = red(mul * canon(t.X, 4));
      if (mul)
        fn(t, mul);
      return;
    }
    if (i == idx || !y[idx]) {
      self(self, t, idx + 1, mul);
      return;
    }
    --y[idx];
    action(t, i, idx, omit,
           [&](Element b, int d) { self(self, b, idx, red(d * mul)); });
    ++y[idx];
  };
  loop(loop, a, 0, 1);
}
void plusrow(const Spot &a, const Index &Y, Sources &src, int64_t *dst) {
  Tri w = a.weight();
  for (int k = 0; k < 5; k++) {
    const Field &x = fields[Y[k]];
    if (a.s - x.s < 4)
      continue;
    Index T{};
    for (int m = 0; m < 6; m++)
      T[m] = Y[m + (m >= k)];
    for (int i : {1, 2}) {
      int q = a.q + (i == 2 ? x.s : 0);
      int pol = i == 1 ? a.u : a.v;
      int e = 10 - w[i] + x.w[i] + ((i == 1 ? a.v : a.u) == i);
      for (int l = 0; l < 3; l++)
        if (x.v[l]) {
          int c = (k % 2 ? 1 : -1) * x.v[l];
          Tri alpha = shift(x.w, l, -1);
          Element t{T, a.u, a.v};
          if (i != l) {
            if (!alpha[pol])
              continue;
            c = red(-alpha[pol] * c);
            --alpha[pol];
            (i == 1 ? t.u : t.v) = l;
          }
          for (int z = 0; z < alpha[i]; z++)
            c = red(c * (e - z));
          if (!c)
            continue;
          cascade(t, i, alpha, i, [&](const Element &g, int d) {
            Spot b{a.s - x.s, q, g.u, g.v};
            auto r = src.M.find(b);
            if (r == src.M.end())
              return;
            auto it = r->second.find(key(g.X, 6));
            if (it == r->second.end())
              return;
            int m = red(c * d);
            for (auto [j, v] : it->second)
              dst[j] -= m * v;
          });
        }
    }
  }
}
void emit(const string &path, const Rank &T, const vector<int> &ids) {
  ofstream out(path);
  for (auto i : T.index) {
    for (auto [j, v] : T.piv[i])
      out << ids[j] << " " << v << " ";
    out << "\n";
  }
}
void do_one(Spot a, bool keep, Block &B) {
  Sources src;
  for (int s = 4; s < a.s; s++)
    for (int q : {a.q, a.q + a.s - s})
      for (int u : {0, 2})
        for (int v : {0, 1})
          src.load({s, q, u, v});
  src.index();
  int d = src.labels.size();
  Matrix rhs(B.y.size(), d);
  if (d) {
    vector<int64_t> tmp(d);
    for (int i = 0; i < B.y.size(); i++) {
      fill(tmp.begin(), tmp.end(), 0);
      plusrow(a, B.y.vec[i], src, tmp.data());
      for (int j = 0; j < d; j++)
        rhs[i][j] = red(int(tmp[j] % P));
    }
  }
  src.M.clear();
  auto &T = *B.upper;
  Matrix Z = T.solve(rhs, keep);
  auto piv = T.rowmask();
  Rank W(d);
  for (int i = 0; i < B.y.size(); i++) {
    vector<int> t(Z.d);
    dotrow(t.data(), Z, T.rows[i]);
    for (int j = d; j < Z.d; j++)
      assert(!t[j]);
    Row r;
    for (int j = 0; j < d; j++)
      if (int c = red(t[j] - rhs[i][j]))
        r.emplace_back(j, c);
    if (piv[i])
      assert(r.empty());
    if (!r.empty())
      assert(W.add(r, 10000000) != -2);
  }
  emit(dir + "test." + a.tag(), W, src.labels);
  if (keep)
    for (int i = 0; i < T.dim; i++)
      src.labels.push_back(globalId++);
  if (keep)
    save(a, B.b, src.labels, Z);
  printf("sector %d %d %d %d %d %d %d %d %d\n", a.s, a.q, a.u, a.v, d, W.count,
         T.dim, globalId, B.b.size());
  fflush(stdout);
}
int main(int argc, char **argv) {
  assert(argc == 5);
  init();
  int start = atoi(argv[1]), last = atoi(argv[2]), floor = atoi(argv[3]);
  dir = string(argv[4]) + "/";
  filesystem::create_directories(dir);
  for (int s = start; s <= last; s++) {
    map<Tri, vector<Spot>> by;
    for (int q = max(0, 31 - s - 18); q <= 18; q++)
      for (int u : {0, 2})
        for (int v : {0, 1}) {
          Spot a{s, q, u, v};
          Tri w = a.weight();
          if (min({w[1], w[2]}) < (s == last ? -7 : -6))
            continue;
          if (s == last && w[0] < floor)
            continue;
          by[w].push_back(a);
        }
    for (auto [w, x] : by) {
      Block B(w);
      B.print();
      for (auto a : x)
        do_one(a, s < last, B);
    }
  }
  return 0;
}
