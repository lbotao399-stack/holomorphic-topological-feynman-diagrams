// Streaming convolution for the marked four-loop numerators.
//
// Input (stdin): a count, then per Legendre key a positive 128-bit weight and
// two lists of (key, value) records. Keys pack eight powers in five bits each.
// Output (stdout): records of eight power bytes and a signed 128-bit value.
// Summary (stderr): record count, multiplication count and, for each point
// given on the command line, the residue of the output polynomial at that
// point modulo 2^61-1.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <mutex>
#include <numeric>
#include <thread>
#include <vector>
using namespace std;

using LL = int64_t;
using W = __int128;
using U64 = uint64_t;
using U128 = unsigned __int128;

struct Item {
  U64 key;
  LL value;
};
struct Line {
  int begin = 0, end = 0;
  W one = 0;
  LL peak = 0;
};
constexpr int B = 5, MASK = 31, ROWS = 1 << (3 * B);
struct Side {
  vector<Item> data;
  vector<Line> rows = vector<Line>(ROWS);
  vector<int> active;
};
struct Pair {
  Side P, Q;
  W weight;
};
struct Output {
  U64 x;
  LL lo, hi;
};
static_assert(sizeof(Output) == 24);

constexpr U64 PR = (U64(1) << 61) - 1;
inline U64 mulmod(U64 a, U64 b) {
  U128 z = U128(a) * b;
  U64 lo = U64(z & PR), hi = U64(z >> 61);
  U64 s = lo + hi;
  return s >= PR ? s - PR : s;
}
inline U64 addmod(U64 a, U64 b) {
  U64 s = a + b;
  return s >= PR ? s - PR : s;
}
inline U64 reduce128(W v) {
  bool neg = v < 0;
  U128 a = neg ? U128(-v) : U128(v);
  U64 r = U64(a % PR);
  return neg && r ? PR - r : r;
}

void readn(void *p, size_t n) {
  char *c = (char *)p;
  while (n) {
    size_t k = fread(c, 1, n, stdin);
    assert(k > 0);
    c += k;
    n -= k;
  }
}

array<int, 8> maxima{};
int lowSize;
void ingest(Side &s, LL n, array<int, 8> &deg) {
  s.data.resize(n);
  readn(s.data.data(), n * sizeof(Item));
  int state = -1;
  for (LL i = 0; i < n; ++i) {
    auto [x, v] = s.data[i];
    assert(x < (U64(1) << 40) && v > INT64_MIN && v);
    int h = int(x & (ROWS - 1));
    if (h != state) {
      assert(!s.rows[h].end);
      state = h;
      s.rows[h].begin = int(i);
      s.active.push_back(h);
    }
    s.rows[h].end = int(i + 1);
    for (int j = 0; j < 8; ++j)
      deg[j] = max(deg[j], int((x >> (B * j)) & MASK));
  }
}
void convert(Side &s) {
  for (auto h : s.active) {
    auto &p = s.rows[h];
    for (int i = p.begin; i < p.end; ++i) {
      LL a = s.data[i].value < 0 ? -s.data[i].value : s.data[i].value;
      p.one += a;
      p.peak = max(p.peak, a);
    }
  }
  for (auto &it : s.data) {
    LL code = 0;
    for (int j = 3; j <= 7; ++j)
      code = code * (maxima[j] + 1) + ((it.key >> (B * j)) & MASK);
    it.key = U64(code);
  }
}
vector<Pair> readall(U64 &work) {
  LL n;
  readn(&n, 8);
  assert(n > 0 && n < 100000);
  vector<Pair> list(n);
  for (auto &t : list) {
    U64 w[2];
    readn(w, 16);
    t.weight = W((U128(w[1]) << 64) | w[0]);
    LL p, q;
    readn(&p, 8);
    readn(&q, 8);
    assert(p > 0 && p < INT32_MAX && q > 0 && q < INT32_MAX);
    work += U64(p) * U64(q);
    array<int, 8> x{}, y{};
    ingest(t.P, p, x);
    ingest(t.Q, q, y);
    for (int k = 0; k < 8; ++k)
      maxima[k] = max(maxima[k], x[k] + y[k]);
    LL a = 0, b = 0;
    for (auto &it : t.P.data)
      a = max(a, it.value < 0 ? -it.value : it.value);
    for (auto &it : t.Q.data)
      b = max(b, it.value < 0 ? -it.value : it.value);
    LL r = 1, s = 1;
    W wt = t.weight;
    assert(wt > 0);
    for (LL z = 2; z < 100000 && wt > 1; ++z)
      while (wt % z == 0) {
        if (W(a) * r * z < INT64_MAX)
          r *= z;
        else if (W(b) * s * z < INT64_MAX)
          s *= z;
        else
          break;
        wt /= z;
      }
    assert(wt == 1);
    for (auto &it : t.P.data)
      it.value *= r;
    for (auto &it : t.Q.data)
      it.value *= s;
  }
  assert(fgetc(stdin) == EOF);
  lowSize = 1;
  for (int j = 0; j < 8; ++j) {
    assert(maxima[j] <= MASK);
    if (j >= 3)
      lowSize *= maxima[j] + 1;
  }
  for (auto &t : list) {
    convert(t.P);
    convert(t.Q);
  }
  return list;
}
template <class Num>
inline void mult(Num *__restrict dst, const Item *__restrict P, int a,
                 const Item *__restrict Q, int b) {
  constexpr int width = 1024;
  for (int k = 0; k < b; k += width) {
    const int last = min(k + width, b);
    int i = 0;
    for (; i + 4 <= a; i += 4) {
      Num *o0 = dst + P[i + 0].key, *o1 = dst + P[i + 1].key,
          *o2 = dst + P[i + 2].key, *o3 = dst + P[i + 3].key;
      const Num w0 = P[i + 0].value, w1 = P[i + 1].value, w2 = P[i + 2].value,
                w3 = P[i + 3].value;
      for (int j = k; j < last; ++j) {
        const auto key = Q[j].key;
        const Num v = Q[j].value;
        o0[key] += w0 * v;
        o1[key] += w1 * v;
        o2[key] += w2 * v;
        o3[key] += w3 * v;
      }
    }
    for (; i < a; ++i) {
      Num *__restrict out = dst + P[i].key;
      const Num w = P[i].value;
      for (int j = k; j < last; ++j)
        out[Q[j].key] += w * Num(Q[j].value);
    }
  }
}
inline int hx(int h, int j) { return (h >> (B * j)) & MASK; }
inline bool below(int p, int h) {
  for (int j = 0; j < 3; ++j)
    if (hx(p, j) > hx(h, j))
      return false;
  return true;
}
template <class Num> U64 run(vector<Pair> &pairs, int h, Num *dst) {
  U64 work = 0;
  for (const auto &z : pairs)
    for (int p : z.P.active) {
      if (!below(p, h))
        continue;
      const auto &qq = z.Q.rows[h - p];
      if (qq.begin == qq.end)
        continue;
      const auto &pp = z.P.rows[p];
      work += U64(pp.end - pp.begin) * (qq.end - qq.begin);
      mult(dst, z.P.data.data() + pp.begin, pp.end - pp.begin,
           z.Q.data.data() + qq.begin, qq.end - qq.begin);
    }
  return work;
}
W common;
bool pairchart = false, partial = false;
// An odd divisor common to the whole output slice, as in soft_distinct.cpp:
// every cleared coefficient is divisible by D/gcd(D,d), with d the product of
// lcm(1..k+1) over the three marked powers k. Zero requests 128-bit sums.
W factor(const vector<Pair> &pairs, int h) {
  W bound = 0;
  for (const auto &z : pairs)
    for (int p : z.P.active) {
      if (!below(p, h))
        continue;
      const auto &a = z.P.rows[p], &b = z.Q.rows[h - p];
      if (a.begin == a.end || b.begin == b.end)
        continue;
      bound += min(a.one * b.peak, b.one * a.peak);
    }
  // In the pair chart the three fractions belong to T_e, T_f and T_f, and
  // the Jacobian raises the middle fraction power by one.
  int top[3] = {1 + hx(h, 0), 1 + hx(h, 1), 1 + hx(h, 2)};
  if (pairchart) {
    top[1] = 2 + hx(h, 1);
    top[2] = 1 + hx(h, 1);
  }
  LL d = 1;
  for (int j = 0; j < 3; ++j) {
    LL n = 1;
    for (LL k = 2; k <= top[j]; ++k)
      n = lcm(n, k);
    d *= n;
  }
  W f = common / W(gcd(LL(common % d), d));
  while (!(f & 1))
    f /= 2;
  return bound / f <= INT64_MAX ? f : W(0);
}

int main(int argc, char **argv) {
  // argv: threads, common denominator, then 8*m integers for m points.
  assert(argc >= 3 && (argc - 3) % 8 == 0);
  // A thread count followed by "p" selects the pair chart, by "s" plain
  // 128-bit sums for a partial set of Legendre keys.
  int jobs = atoi(argv[1]);
  pairchart = strchr(argv[1], 'p') != nullptr;
  partial = strchr(argv[1], 's') != nullptr;
  for (const char *p = argv[2]; *p; ++p)
    common = common * 10 + (*p - '0');
  assert(common > 0);
  int m = (argc - 3) / 8;
  vector<array<vector<U64>, 8>> powers(m);
  U64 expected = 0;
  auto pairs = readall(expected);
  for (int t = 0; t < m; ++t)
    for (int j = 0; j < 8; ++j) {
      LL v = atoll(argv[3 + 8 * t + j]);
      assert(v > 0);
      auto &pw = powers[t][j];
      pw.resize(MASK + 1);
      pw[0] = 1;
      for (int e = 1; e <= MASK; ++e)
        pw[e] = mulmod(pw[e - 1], U64(v) % PR);
    }
  vector<U64> low(lowSize);
  vector<array<U64, 5>> lowexp(lowSize);
  for (int t = 0; t < lowSize; ++t) {
    int z = t;
    U64 code = 0;
    for (int j = 7; j >= 3; --j) {
      int e = z % (maxima[j] + 1);
      code |= U64(e) << (8 * j);
      lowexp[t][j - 3] = U64(e);
      z /= maxima[j] + 1;
    }
    low[t] = code;
  }
  vector<int> order;
  for (int i = 0; i <= maxima[0]; ++i)
    for (int j = 0; j <= maxima[1]; ++j)
      for (int k = 0; k <= maxima[2]; ++k)
        order.push_back(i + (j << B) + (k << (2 * B)));
  atomic<int> next = 0;
  atomic<U64> count = 0, records = 0;
  vector<U64> residue(m, 0);
  mutex lock;
  auto worker = [&]() {
    vector<W> dst(lowSize);
    vector<U64> fast(lowSize);
    vector<Output> result;
    vector<U64> res(m, 0);
    vector<vector<U64>> lowpow(m, vector<U64>(lowSize));
    for (int t = 0; t < m; ++t)
      for (int z = 0; z < lowSize; ++z) {
        U64 a = 1;
        for (int j = 3; j <= 7; ++j)
          a = mulmod(a, powers[t][j][lowexp[z][j - 3]]);
        lowpow[t][z] = a;
      }
    while (true) {
      int step = next++;
      if (step >= int(order.size()))
        break;
      int h = order[step];
      U64 todo;
      W f = partial ? W(0) : factor(pairs, h);
      if (f) {
        fill(fast.begin(), fast.end(), 0);
        todo = run(pairs, h, fast.data());
        U64 c = 1;
        for (int i = 0; i < 6; ++i)
          c *= 2 - U64(f) * c;
        assert(U64(f) * c == 1);
        for (int j = 0; j < lowSize; ++j)
          dst[j] = W(LL(fast[j] * c)) * f;
      } else {
        fill(dst.begin(), dst.end(), 0);
        todo = run(pairs, h, dst.data());
      }
      U64 high = U64(hx(h, 0)) + (U64(hx(h, 1)) << 8) + (U64(hx(h, 2)) << 16);
      vector<U64> hp(m);
      for (int t = 0; t < m; ++t)
        hp[t] = mulmod(mulmod(powers[t][0][hx(h, 0)], powers[t][1][hx(h, 1)]),
                       powers[t][2][hx(h, 2)]);
      result.clear();
      for (int z = 0; z < lowSize; ++z) {
        W v = dst[z];
        if (!v)
          continue;
        result.push_back({high + low[z], LL(v), LL(v >> 64)});
        U64 r = reduce128(v);
        for (int t = 0; t < m; ++t)
          res[t] = addmod(res[t], mulmod(r, mulmod(hp[t], lowpow[t][z])));
      }
      lock_guard<mutex> guard(lock);
      if (!result.empty()) {
        size_t k = fwrite(result.data(), sizeof(Output), result.size(), stdout);
        assert(k == result.size());
      }
      count += todo;
      records += result.size();
    }
    lock_guard<mutex> guard(lock);
    for (int t = 0; t < m; ++t)
      residue[t] = addmod(residue[t], res[t]);
  };
  vector<thread> pool;
  for (int j = 0; j < jobs; ++j)
    pool.emplace_back(worker);
  for (auto &t : pool)
    t.join();
  fflush(stdout);
  assert(count == expected);
  fprintf(stderr, "%llu %llu", (unsigned long long)records.load(),
          (unsigned long long)count.load());
  for (int t = 0; t < m; ++t)
    fprintf(stderr, " %llu", (unsigned long long)residue[t]);
  fprintf(stderr, "\n");
  return 0;
}
