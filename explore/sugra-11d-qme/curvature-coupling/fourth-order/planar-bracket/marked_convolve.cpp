// Fraction moments for the marked four-loop heat integral.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
#if defined(USE_SME)
#include <arm_sme.h>
#endif

#ifdef NDEBUG
#error "Enable assertions when building the marked contraction."
#endif
#include <memory>
namespace marked {
using namespace std;
using I = int16_t;
using L = int64_t;
using U = uint64_t;
using Wide = __int128;
using Big = unsigned __int128;
using Key = uint32_t;
constexpr int rows = 4096;
constexpr int items = 1 << 20;
constexpr int mask = items - 1;
constexpr int primes[] = {65521, 65519, 65497, 65479,
                          65449, 65447, 65437, 65423};
constexpr int np = sizeof(primes) / sizeof(*primes);
constexpr Big limit = (Big(1) << 127) - 1;
int jobs = 1;
bool trace = true;
const auto start = chrono::steady_clock::now();
template <class... T> void logmsg(T... t) {
  if (!trace)
    return;
  cerr << chrono::duration<double>(chrono::steady_clock::now() - start).count();
  ((cerr << " " << t), ...);
  cerr << '\n';
}
template <class F> void parallel(int n, F work) {
  atomic<int> next = 0;
  vector<thread> pool;
  for (int j = 0; j < jobs; j++)
    pool.emplace_back([&] {
      while (true) {
        int k = next++;
        if (k >= n)
          break;
        work(k);
      }
    });
  for (auto &t : pool)
    t.join();
}
inline int digit(int k, int j) { return (k >> (4 * j)) & 15; }
inline bool subset(int u, int h) {
  return u <= h && (u & 15) <= (h & 15) && (u & 240) <= (h & 240);
}
template <class V> void write_many(FILE *f, const V *data, size_t n) {
  if (n)
    assert(fwrite(data, sizeof(V), n, f) == n);
}
template <class V> void read_many(FILE *f, V *data, size_t n) {
  if (n)
    assert(fread(data, sizeof(V), n, f) == n);
}
struct Small {
  Key k;
  int32_t v;
};
struct Input {
  U key;
  L v;
};
static_assert(sizeof(Small) == 8 && sizeof(Input) == 16);
struct Data {
  vector<Small> parts[rows];
  int high[8]{}, beta[3]{};
  U norm = 0, peak = 0;
  void read(FILE *f) {
    U n;
    read_many(f, &n, 1);
    vector<Input> buf(65536);
    while (n) {
      auto size = min<U>(n, buf.size());
      n -= size;
      read_many(f, buf.data(), size);
      for (int i = 0; i < (int)size; i++) {
        auto [k, v] = buf[i];
        int h = k & 4095;
        assert((k >> 44) == 0 && v >= -INT32_MAX && v <= INT32_MAX);
        assert(subset(k >> 32, h));
        for (int j = 0; j < 8; j++)
          high[j] = max(high[j], int((k >> (4 * j)) & 15));
        for (int j = 0; j < 3; j++)
          beta[j] = max(beta[j], digit(k >> 32, j));
        parts[h].push_back({Key(k >> 12), int32_t(v)});
        assert(norm < UINT64_MAX - U(abs(v)));
        norm += abs(v);
        peak = max(peak, U(abs(v)));
      }
    }
  }
  void load(const Data &a, const Data &b) {
    for (int i = 0; i < 8; i++) {
      high[i] = a.high[i] + b.high[i];
      assert(high[i] <= 15);
    }
    for (int i = 0; i < 3; i++) {
      beta[i] = a.beta[i] + b.beta[i];
      assert(beta[i] <= 15);
    }
  }
};
struct Layout {
  int width[5]{}, n = 1;
  vector<int> where, back;
  explicit Layout(const int *h) : where(items) {
    for (int i = 0; i < 5; i++) {
      width[i] = h[i + 3] + 1;
      n *= width[i];
    }
    assert(n > 0 && n <= items);
    for (int i = 0; i < items; i++) {
      int a = 0;
      for (int j = 4; j >= 0; j--)
        a = a * width[j] + digit(i, j);
      where[i] = a;
    }
    for (int i = 0; i < n; i++) {
      int k = i, v = 0;
      for (int j = 0; j < 5; j++) {
        v |= (k % width[j]) << (4 * j);
        k /= width[j];
      }
      back.push_back(v);
      assert(where[v] == i);
    }
  }
};
struct InPlane {
  vector<int> offsets, betas;
  vector<I> values;
  vector<array<int, 17>> edges;
  U norm = 0, peak = 0;
  int maxb[3]{};
  U file = 0, length = 0;
  int stride = 0;
  void store(FILE *f, vector<Small> &v, const Layout &dst) {
    if (v.empty())
      return;
    vector<int> ord(items, -1);
    vector<int> loc(rows, -1);
    vector<U> sums;
    for (auto [k, c] : v) {
      int b = k >> 20;
      int j = k & mask;
      if (ord[j] < 0) {
        ord[j] = 0;
        offsets.push_back(j);
      }
      loc[b] = 0;
      for (int i = 0; i < 3; i++) {
        assert(digit(b, i) <= 8);
        maxb[i] = max(maxb[i], digit(b, i));
      }
    }
    sort(offsets.begin(), offsets.end());
    const int n = offsets.size();
    for (int i = 0; i < n; i++) {
      ord[offsets[i]] = i;
      offsets[i] = dst.where[offsets[i]];
      assert(offsets[i] < dst.n);
    }
    sums.resize(n);
    for (int j = 0; j < 3; j++) {
      int step = 1 << (4 * j);
      for (int b = rows - 1; b >= 0; b--)
        if (loc[b] >= 0 && digit(b, j))
          loc[b - step] = 0;
    }
    for (int j = 0; j < rows; j++)
      if (loc[j] >= 0) {
        loc[j] = betas.size();
        betas.push_back(j);
      }
    stride = (n + 31) / 32 * 32;
    assert(U(stride) * ((betas.size() + 3) / 4 * 4) <= INT32_MAX);
    for (auto &[k, c] : v) {
      int i = ord[k & mask];
      U z = abs(L(c));
      assert(norm <= UINT64_MAX - z);
      sums[i] += z;
      norm += z;
      k = unsigned(loc[k >> 20]) * stride + i;
    }
    peak = *max_element(sums.begin(), sums.end());
    for (int j = 0; j < 3; j++) {
      int step = 1 << (4 * j);
      for (int b : betas) {
        if (digit(b, j))
          continue;
        int len = 1;
        while (len < 16 && loc[b + step * len] >= 0)
          len++;
        if (len == 1)
          continue;
        auto &row = edges.emplace_back();
        row[0] = len;
        for (int k = 0; k < len; k++)
          row[k + 1] = loc[b + step * k];
      }
    }
    file = ftello(f);
    length = v.size();
    write_many(f, v.data(), length);
  }
};
struct Layer {
  vector<InPlane> p;
  FILE *f;
  U bytes = 0, entries = 0, count = 0;
  Layer() : p(rows), f(tmpfile()) { assert(f); }
  Layer(const Layer &) = delete;
  ~Layer() { fclose(f); }
  void add(int h, vector<Small> &v, const Layout &dst) {
    if (!v.empty()) {
      auto &u = p[h];
      u.store(f, v, dst);
      count += u.offsets.size();
      bytes += u.stride * u.betas.size() * sizeof(I);
      entries += u.length;
    }
  }
  void finish() {
    assert(!fflush(f));
    logmsg("input terms, columns, bytes", entries, count, bytes);
  }
  void product(Data &a, Data &b, Data &c, const Layout &dst) {
    c.load(a, b);
    Layout low(c.high);
    assert(min(Big(a.norm) * b.peak, Big(b.norm) * a.peak) <= INT64_MAX);
    auto index = [&](Data &d) {
      for (auto &v : d.parts)
        for (auto &[k, w] : v)
          k = (k & ~mask) | low.where[k & mask];
    };
    index(a);
    index(b);
    vector<L> val;
    vector<Small> v;
    for (int h = 0; h < rows; h++) {
      int m[3];
      int bs = 1;
      bool ok = true;
      for (int r = 0; r < 3; r++) {
        if (digit(h, r) > c.high[r])
          ok = false;
        m[r] = 1 + min(c.beta[r], digit(h, r));
        bs *= m[r];
      }
      if (!ok)
        continue;
      assert(U(bs) * low.n <= INT32_MAX);
      int place[rows]{};
      vector<int> used;
      for (int k = 0; k < rows; k++) {
        if ((k & 15) >= m[0] || digit(k, 1) >= m[1] || digit(k, 2) >= m[2])
          continue;
        place[k] = int(used.size()) * low.n;
        used.push_back(k);
      }
      assert(bs == (int)used.size());
      bool initialized = false;
      for (int d = 0; d <= h; d++)
        if (!b.parts[d].empty() && subset(d, h) && !a.parts[h - d].empty()) {
          if (!initialized) {
            val.assign(bs * low.n, 0);
            initialized = true;
          }
          for (auto [x, r] : b.parts[d])
            for (auto [y, s] : a.parts[h - d]) {
              Key k = x + y;
              val[place[k >> 20] + (k & mask)] += L(r) * s;
            }
        }
      if (!initialized)
        continue;
      v.clear();
      for (int k : used) {
        auto row = val.data() + place[k];
        for (int t = 0; t < low.n; t++)
          if (row[t]) {
            assert(row[t] >= -INT32_MAX && row[t] <= INT32_MAX);
            v.push_back({(Key(k) << 20) | Key(low.back[t]), int32_t(row[t])});
          }
      }
      add(h, v, dst);
    }
    finish();
  }
  void read(Data &d, const Layout &dst) {
    for (int h = 0; h < rows; h++) {
      add(h, d.parts[h], dst);
      vector<Small>().swap(d.parts[h]);
    }
    finish();
  }
};
struct Field {
  int p;
  U inv;
  I leg[16][16]{};
  bool right;
  explicit Field(int prime, bool side)
      : p(prime), inv((U(1) << 48) / prime), right(side) {
    for (int j = 0; j < 16; j++)
      for (int l = 0; l <= j; l++) {
        int r = 1;
        for (int k = 1; k <= l; k++)
          r = red(L(r) * (j + 1 - k));
        for (int k = 1; k <= l + 1; k++)
          r = red(L(r) * inverse(j + k));
        leg[l][j] = red(r * (side ? 2 * l + 1 : 1));
      }
  }
  inline I red(L a) const {
    assert(a > -(L(1) << 46) && a < (L(1) << 46));
    const L q = (Wide(a) * inv) >> 48;
    L r = a - p * q;
    if (r > p / 2)
      r -= p;
    if (r < -p / 2)
      r += p;
    return I(r);
  }
  int inverse(int n) const {
    int e = p - 2, r = 1;
    while (e) {
      if (e & 1)
        r = red(L(r) * n);
      n = red(L(n) * n);
      e >>= 1;
    }
    return r;
  }
};
} // namespace marked

#include <unistd.h>
namespace marked {
void project(Layer &t, int prime, bool right) {
  Field F(prime, right);
  parallel(rows, [&](int h) {
    auto &r = t.p[h];
    if (!r.length)
      return;
    vector<Small> v(r.length);
    auto need = r.length * sizeof(Small);
    assert(pread(fileno(t.f), v.data(), need, r.file) == (ssize_t)need);
    int stride = r.stride;
    auto &a = r.values;
    a.assign(r.betas.size() * stride, 0);
    for (auto [k, c] : v)
      a[k] = F.red(c);
    for (const auto &indices : r.edges) {
      int n = indices[0];
      for (int k = 0; k < n; k++) {
        auto vv = a.data() + indices[k + 1] * stride;
        for (int i = 0; i < stride; i++) {
          L z = 0;
          for (int j = k; j < n; j++)
            z += L(F.leg[k][j]) * a[indices[j + 1] * stride + i];
          vv[i] = F.red(z);
        }
      }
    }
  });
}
struct Pair {
  InPlane *l, *r;
  vector<pair<int, int>> columns;
  U work;
  Pair(InPlane &a, InPlane &b) : l(&a), r(&b) {
    int i = 0, j = 0;
    while (i < (int)a.betas.size() && j < (int)b.betas.size()) {
      if (a.betas[i] < b.betas[j])
        i++;
      else if (a.betas[i] > b.betas[j])
        j++;
      else {
        columns.emplace_back(i, j);
        i++;
        j++;
      }
    }
    work = U(a.offsets.size()) * b.offsets.size();
    assert(!columns.empty());
  }
};
struct Block {
  int h = -1, count = 0;
  U den = 1, work = 0;
  Big bound = 0;
  vector<Pair> pairs;
  U clocks[np]{};
  void plan(int k, Layer &P, Layer &Q) {
    int high[3]{};
    Big acc = 0;
    h = k;
    for (int i = 0; i <= h; i++) {
      auto &a = P.p[i], &b = Q.p[h - i];
      if (!a.length || !b.length || !subset(i, h))
        continue;
      for (int v = 0; v < 3; v++)
        high[v] = max(high[v], a.maxb[v] + b.maxb[v]);
      auto &pair = pairs.emplace_back(a, b);
      auto part = min(Big(a.norm) * b.peak, Big(b.norm) * a.peak);
      assert(part <= limit - bound);
      bound += part;
      acc += Big(min(a.offsets.size(), b.offsets.size())) * pair.columns.size();
      work += pair.work;
    }
    if (pairs.empty())
      return;
    assert(bound > 0 && acc < (U(1) << 33));
    for (int j = 0; j < 3; j++) {
      assert(high[j] <= digit(h, j));
      U d = 1;
      for (int k = 2; k <= 1 + high[j]; k++)
        d = lcm(d, U(k));
      den *= d;
    }
    assert(bound <= limit / den);
    bound *= den;
    Big prod = 1;
    while (prod <= bound * 2) {
      assert(count < np);
      prod *= primes[count++];
    }
  }
};
#if defined(USE_SME)
__arm_locally_streaming int lanes() { return svcnth(); }
__arm_new("za") __arm_locally_streaming void mm(const I *lhs, const I *rhs,
                                                int m, int n, int k, L *t) {
  const auto b = svptrue_b16();
  const auto w = svptrue_b64();
  for (int p = 0; p < m; p += 16)
    for (int q = 0; q < n; q += 32) {
      svzero_za();
      for (int z = 0; z < k; z += 4) {
        auto a0 = svld1_s16(b, lhs + p * k + z * 16);
        auto a1 = svld1_s16(b, lhs + p * k + z * 16 + 32);
        auto b0 = svld1_s16(b, rhs + q * k + z * 32);
        auto b1 = svld1_s16(b, rhs + q * k + z * 32 + 32);
        auto b2 = svld1_s16(b, rhs + q * k + z * 32 + 64);
        auto b3 = svld1_s16(b, rhs + q * k + z * 32 + 96);
        svmopa_za64_s16_m(0, b, b, a0, b0);
        svmopa_za64_s16_m(1, b, b, a0, b1);
        svmopa_za64_s16_m(2, b, b, a0, b2);
        svmopa_za64_s16_m(3, b, b, a0, b3);
        svmopa_za64_s16_m(4, b, b, a1, b0);
        svmopa_za64_s16_m(5, b, b, a1, b1);
        svmopa_za64_s16_m(6, b, b, a1, b2);
        svmopa_za64_s16_m(7, b, b, a1, b3);
      }
      for (int i = 0; i < 8; i++) {
#define W(j)                                                                   \
  svst1_hor_za64(j, i, w, t + (p + i + j / 4 * 8) * n + q + (j % 4) * 8)
        W(0);
        W(1);
        W(2);
        W(3);
        W(4);
        W(5);
        W(6);
        W(7);
#undef W
      }
    }
}
#else
void mm(const I *lhs, const I *rhs, int m, int n, int k, L *t) {
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++) {
      L s = 0;
      for (int z = 0; z < k; z++)
        s += L(lhs[i / 16 * 16 * k + z / 4 * 64 + i % 16 * 4 + z % 4]) *
             rhs[j / 32 * 32 * k + z / 4 * 128 + j % 32 * 4 + z % 4];
      t[i * n + j] = s;
    }
}
#endif
template <int step>
void pack(const InPlane &p, const vector<pair<int, int>> &cols, int k, I *dst) {
  int stride = p.stride;
  const auto src = [&](int j) {
    return j >= (int)cols.size()
               ? -1
               : (step == 16 ? cols[j].first : cols[j].second) * stride;
  };
  for (int j = 0; j < k; j += 4) {
    int a = src(j), b = src(j + 1), c = src(j + 2), d = src(j + 3);
    for (int i = 0; i < stride; i += step) {
      auto v = &p.values[i];
      auto y = dst + i * k + j * step;
      for (int l = 0; l < step; l++) {
        y[4 * l] = v[a + l];
        y[4 * l + 1] = b < 0 ? 0 : v[b + l];
        y[4 * l + 2] = c < 0 ? 0 : v[c + l];
        y[4 * l + 3] = d < 0 ? 0 : v[d + l];
      }
    }
  }
}
inline void scatter(L *__restrict dst, const int *__restrict x,
                    const int *__restrict y, const L *__restrict t, int m,
                    int n, int stride) {
  int i = 0;
  for (; i + 3 < m; i += 4) {
    auto d0 = dst + x[i], d1 = dst + x[i + 1], d2 = dst + x[i + 2],
         d3 = dst + x[i + 3];
    for (int j = 0; j < n; j++) {
      int a = y[j];
      d0[a] += t[i * stride + j];
      d1[a] += t[(i + 1) * stride + j];
      d2[a] += t[(i + 2) * stride + j];
      d3[a] += t[(i + 3) * stride + j];
    }
  }
  for (; i < m; i++)
    for (int j = 0; j < n; j++)
      dst[x[i] + y[j]] += t[i * stride + j];
}
constexpr int M = 64, N = 128;
void evaluate(Block &h, vector<L> &dst) {
  vector<I> a, b;
  alignas(64) L buf[M * N];
  for (const auto &pair : h.pairs) {
    const auto &x = *pair.l;
    const auto &y = *pair.r;
    int k = (int(pair.columns.size()) + 3) / 4 * 4;
    int m = x.offsets.size(), n = y.offsets.size();
    if (pair.work < 512) {
      for (auto [u, v] : pair.columns)
        for (int i = 0; i < m; i++)
          for (int j = 0; j < n; j++)
            dst[x.offsets[i] + y.offsets[j]] +=
                L(x.values[u * x.stride + i]) * y.values[v * y.stride + j];
      continue;
    }
    a.resize(x.stride * k);
    b.resize(y.stride * k);
    pack<16>(x, pair.columns, k, a.data());
    pack<32>(y, pair.columns, k, b.data());
    for (int i = 0; i < m; i += M)
      for (int j = 0; j < n; j += N) {
        int l = min(M, m - i), r = min(N, n - j);
        int stride = (r + 31) / 32 * 32;
        mm(a.data() + i * k, b.data() + j * k, (l + 15) / 16 * 16, stride, k,
           buf);
        scatter(dst.data(), x.offsets.data() + i, y.offsets.data() + j, buf, l,
                r, stride);
      }
  }
}
struct Exper {
  vector<Block> blocks;
  Layer left, right;
  int high[8]{};
  unique_ptr<Layout> dst;
  void load(const char *input) {
    FILE *f = fopen(input, "rb");
    assert(f);
    auto a = make_unique<Data>(), b = make_unique<Data>(),
         c = make_unique<Data>();
    a->read(f);
    b->read(f);
    c->read(f);
    assert(fgetc(f) == EOF);
    fclose(f);
    Data t;
    t.load(*a, *b);
    int size = 1;
    for (int j = 0; j < 8; j++) {
      high[j] = t.high[j] + c->high[j];
      assert(high[j] <= 15);
      if (j >= 3)
        size *= high[j] + 1;
    }
    dst = make_unique<Layout>(high);
    logmsg("layout", size);
    left.product(*a, *b, t, *dst);
    a.reset();
    b.reset();
    right.read(*c, *dst);
    long double n = 0, cost = 0;
    U cnt = 0;
    blocks.reserve(rows);
    for (int h = 0; h < rows; h++) {
      auto &r = blocks.emplace_back();
      r.plan(h, left, right);
      if (!r.work) {
        blocks.pop_back();
        continue;
      }
      cnt += r.work;
      n += r.count * r.work;
      for (auto &p : r.pairs)
        cost += p.work * p.columns.size() * r.count;
    }
    sort(blocks.begin(), blocks.end(),
         [](const Block &a, const Block &b) { return a.work > b.work; });
    logmsg("blocks, dots, residue dots, MAC", blocks.size(), cnt, n, cost);
  }
  void integrate(const char *path) {
    assert(!blocks.empty());
    int n = 0;
    U den = 1;
    for (const auto &r : blocks) {
      n = max(n, r.count);
      den = lcm(den, r.den);
    }
    FILE *files[np]{};
    mutex lock;
    // Store only nonzero modular coefficients. A mask records their addresses.
    const int m = (dst->n + 63) / 64;
    for (int t = 0; t < n; t++) {
      int p = primes[t];
      files[t] = tmpfile();
      assert(files[t]);
      project(left, p, false);
      project(right, p, true);
      auto t0 = chrono::steady_clock::now();
      logmsg("projected at", p);
      atomic<U> work = 0;
      parallel(blocks.size(), [&](int k) {
        auto &r = blocks[k];
        if (r.count <= t)
          return;
        vector<L> x(dst->n);
        evaluate(r, x);
        vector<U> maskv(m);
        vector<uint16_t> s;
        for (int j = 0; j < dst->n; j++) {
          L z = x[j] % p;
          if (!z)
            continue;
          maskv[j / 64] |= U(1) << (j % 64);
          s.push_back(z > 0 ? z : z + p);
        }
        work += r.work;
        lock_guard<mutex> guard(lock);
        r.clocks[t] = ftello(files[t]);
        write_many(files[t], maskv.data(), maskv.size());
        write_many(files[t], s.data(), s.size());
      });
      assert(!fflush(files[t]));
      double elapsed =
          chrono::duration<double>(chrono::steady_clock::now() - t0).count();
      logmsg("completed", p, work.load(), "rate Gdot/s",
             1e-9 * work.load() / elapsed);
    }
    for (auto *t : {&left, &right})
      for (auto &r : t->p)
        vector<I>().swap(r.values);
    U prodI[np]{};
    Big modulus[np + 1]{1};
    for (int j = 0; j < n; j++) {
      int p = primes[j];
      Field F(p, false);
      prodI[j] = (p + F.inverse(int(modulus[j] % p))) % p;
      modulus[j + 1] = modulus[j] * p;
      assert((prodI[j] * U(modulus[j] % p)) % p == 1);
    }
    vector<U> code(dst->n);
    for (int i = 0; i < dst->n; i++)
      for (int j = 0; j < 5; j++)
        code[i] |= U(digit(dst->back[i], j)) << ((3 + j) * 8);
    FILE *out = fopen(path, "wb");
    assert(out);
    struct Record {
      U key, lo, hi;
    };
    static_assert(sizeof(Record) == 24);
    U count = 0;
    parallel(blocks.size(), [&](int k) {
      auto &r = blocks[k];
      vector<Big> v(dst->n);
      vector<U> masks(m), active(m);
      vector<uint16_t> values(dst->n);
      for (int j = 0; j < r.count; j++) {
        int p = primes[j];
        auto f = fileno(files[j]);
        auto a = r.clocks[j];
        assert(pread(f, masks.data(), m * 8, a) == m * 8);
        int cnt = 0;
        for (int b = 0; b < m; b++) {
          cnt += popcount(masks[b]);
          active[b] |= masks[b];
        }
        assert(pread(f, values.data(), cnt * 2, a + m * 8) == cnt * 2);
        U fac = prodI[j];
        int q = 0;
        U sj = r.den % p;
        for (int b = 0; b < m; b++)
          for (U d = active[b]; d; d &= d - 1) {
            int e = countr_zero(d);
            int h = b * 64 + e;
            U z = (masks[b] >> e & 1) ? values[q++] : 0;
            U corr = ((sj * z + p - U(v[h] % p)) * fac) % p;
            v[h] += modulus[j] * corr;
          }
        assert(q == cnt);
      }
      Big mod = modulus[r.count];
      assert(r.bound <= limit / (den / r.den));
      vector<Record> ans;
      U code0 = digit(r.h, 0) + (digit(r.h, 1) << 8) + (digit(r.h, 2) << 16);
      for (int b = 0; b < m; b++)
        for (U d = active[b]; d; d &= d - 1) {
          int e = countr_zero(d);
          int h = b * 64 + e;
          Big z = v[h];
          assert(z && z < mod && min(z, mod - z) <= r.bound);
          const Wide t =
              (z <= mod / 2 ? Wide(z) : -Wide(mod - z)) * Wide(den / r.den);
          ans.push_back({code0 | code[h], U(t), U(Big(t) >> 64)});
        }
      lock_guard<mutex> guard(lock);
      write_many(out, ans.data(), ans.size());
      count += ans.size();
    });
    assert(!fclose(out));
    for (int j = 0; j < n; j++)
      assert(!fclose(files[j]));
    logmsg("output", count, "denominator", den);
    cout << count << " " << den << endl;
  }
};
} // namespace marked
int main(int argc, char **argv) {
  using namespace marked;
#if defined(USE_SME)
  assert(lanes() == 32);
#endif
  static_assert(endian::native == endian::little);
  assert(argc == 4);
  jobs = atoi(argv[2]);
  assert(jobs > 0);
  for (int p : primes)
    for (int d = 2; d * d <= p; d++)
      assert(p % d);
  Exper E;
  E.load(argv[1]);
  E.integrate(argv[3]);
}
