// Numerical integer kernels for soft_distinct.py. See soft_distinct.md.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
using namespace std;
namespace jets {

using LL = int64_t;
using Wide = __int128;
constexpr int width = 81;
using Row = array<LL, width>;
struct Node {
  int edge, slot, n, x[10], y[10], y2[10], basis[10][10];
};
struct Term {
  int h[4], p[4], sign;
  int coeff[16][27][2];
};
int C[4][9], m[3], particular[9][9], Q[3][2];
int T[9], X[3];
Node nodes[8];
vector<Term> terms;
LL minor3(LL M[4][4], int i, int j) {
  int a = (i + 1) % 4, b = (i + 2) % 4, c = (i + 3) % 4;
  int x = (j + 1) % 4, y = (j + 2) % 4, z = (j + 3) % 4;
  // A cyclic permutation of three retained indices has positive sign.
  return M[a][x] * (M[b][y] * M[c][z] - M[b][z] * M[c][y]) -
         M[a][y] * (M[b][x] * M[c][z] - M[b][z] * M[c][x]) +
         M[a][z] * (M[b][x] * M[c][y] - M[b][y] * M[c][x]);
}
void compute(Row &res) {
  LL M[4][4] = {}, adj[4][4], U = 0, W[9][9] = {};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      for (int k = 0; k < 9; ++k)
        M[i][j] += T[k] * C[i][k] * C[j][k];
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      adj[i][j] = ((i + j) % 2 ? -1 : 1) * minor3(M, j, i);
      if (i == 0)
        U += M[j][i] * adj[i][j];
    }
  assert(U > 0 && U <= 6561);
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j) {
      for (int x = 0; x < 4; ++x)
        for (int y = 0; y < 4; ++y)
          W[i][j] += C[x][i] * C[y][j] * adj[x][y];
      assert(abs(W[i][j]) <= 2187);
    }
  LL L[9][9], value[9][2];
  for (int g = 0; g < 9; ++g)
    for (int k = 0; k < 9; ++k) {
      L[g][k] = U * particular[g][k];
      for (int j = 0; j < 9; ++j)
        L[g][k] -= W[k][j] * T[j] * particular[g][j];
    }
  for (int k = 0; k < 9; ++k) {
    for (int i = 0; i < 2; ++i) {
      value[k][i] =
          L[m[i]][k] - L[m[2]][k] - W[k][m[i]] * X[i] + W[k][m[2]] * X[2];
      assert(abs(value[k][i]) <= U);
    }
    for (int g = 0; g < 9; ++g) {
      L[g][k] += X[0] * W[k][m[0]];
      assert(abs(L[g][k]) <= U && abs(L[g][k] - T[g] * W[k][g]) <= U);
    }
  }
  Wide sums[width] = {};
  for (const auto &z : terms) {
    auto [i, j, k, h] = z.p;
    LL pf =
        z.sign * (W[i][j] * W[k][h] + W[i][k] * W[j][h] + W[i][h] * W[j][k]);
    if (!pf)
      continue;
    for (int mask = 0; mask < 16; ++mask) {
      int bit[4];
      LL w[4], diff[4];
      for (int t = 0; t < 4; ++t) {
        bit[t] = (mask >> t) & 1;
        w[t] = value[z.h[t]][bit[t]];
      }
      LL a = w[0] * w[1], b = w[2] * w[3], val = a * b;
      diff[0] = w[1] * b;
      diff[1] = w[0] * b;
      diff[2] = a * w[3];
      diff[3] = a * w[2];
      Wide base = Wide(pf) * val;
      for (int g = 0; g < 9; ++g) {
        LL at0[2] = {}, at1[2] = {};
        for (int t = 0; t < 4; ++t) {
          int s = z.h[t];
          at0[bit[t]] += diff[t] * L[g][s];
          at1[bit[t]] += diff[t] * (L[g][s] - T[g] * W[s][g]);
        }
        for (int q = 0; q < 3; ++q) {
          int slot = g * 3 + q;
          auto [r, d] = z.coeff[mask][slot];
          if (!r && !d)
            continue;
          sums[3 * slot] += base * r;
          sums[3 * slot + 1] +=
              base * d + Wide(pf) * r * (Q[q][0] * at0[0] + Q[q][1] * at0[1]);
          sums[3 * slot + 2] +=
              base * d + Wide(pf) * r * (Q[q][0] * at1[0] + Q[q][1] * at1[1]);
        }
      }
    }
  }
  // The four vertical columns have already removed four powers of U.
  LL divisor = T[m[0]] * U * U * U;
  for (int k = 0; k < width; ++k) {
    assert(sums[k] % divisor == 0);
    auto x = sums[k] / divisor;
    assert(x > -(Wide(1) << 50) && x < (Wide(1) << 50));
    res[k] = LL(x);
  }
}
void interpolate() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  for (auto &row : C)
    for (auto &x : row)
      cin >> x;
  for (auto &x : m)
    cin >> x;
  for (auto &row : particular)
    for (auto &x : row)
      cin >> x;
  for (auto &row : Q)
    for (auto &x : row)
      cin >> x;
  int size = 1;
  fill(T, T + 9, 1);
  for (Node &r : nodes) {
    cin >> r.edge >> r.slot >> r.n;
    assert(r.n == 3 || r.n == 6 || (r.n == 10 && r.slot == 0 && m[0] == m[1]));
    size *= r.n;
    for (int i = 0; i < r.n; ++i) {
      cin >> r.x[i] >> r.y[i];
      if (r.n == 10)
        cin >> r.y2[i];
    }
    for (int i = 0; i < r.n; ++i)
      for (int j = 0; j < r.n; ++j)
        cin >> r.basis[i][j];
  }
  assert(size == 52488 || size == 43740);
  int count;
  cin >> count;
  assert(count > 0 && count <= 70);
  terms.resize(count);
  for (auto &r : terms) {
    for (auto &x : r.h)
      cin >> x;
    for (auto &x : r.p)
      cin >> x;
    cin >> r.sign;
    for (auto &a : r.coeff)
      for (auto &b : a)
        for (int &x : b)
          cin >> x;
    assert(cin.good());
  }
  vector<Row> grid(size);
  // Values of 81 jets on a tensor-product interpolation grid.
  for (int w = 0; w < size; ++w) {
    int code = w;
    for (const auto &r : nodes) {
      int j = code % r.n;
      T[r.edge] = r.x[j];
      if (r.slot >= 0)
        X[r.slot] = r.y[j];
      if (r.n == 10)
        X[1] = r.y2[j];
      code /= r.n;
    }
    compute(grid[w]);
  }
  // Each local inverse is supplied multiplied by two.
  int stride = 1;
  for (const auto &r : nodes) {
    for (int base = 0; base < size; base += r.n * stride)
      for (int t = 0; t < stride; ++t) {
        Row next[10] = {};
        for (int i = 0; i < r.n; ++i)
          for (int j = 0; j < r.n; ++j) {
            int c = r.basis[i][j];
            if (!c)
              continue;
            const Row &old = grid[base + t + j * stride];
            for (int k = 0; k < width; ++k)
              next[i][k] += c * old[k];
          }
        for (int i = 0; i < r.n; ++i)
          for (int k = 0; k < width; ++k) {
            assert(next[i][k] % 2 == 0);
            LL v = next[i][k] / 2;
            assert(abs(v) < (LL(1) << 50));
            grid[base + t + i * stride][k] = v;
          }
      }
    stride *= r.n;
  }
  for (int w = 0; w < size; ++w)
    if (any_of(grid[w].begin(), grid[w].end(), [](LL v) { return v != 0; })) {
      cout << w;
      for (LL v : grid[w])
        cout << ' ' << v;
      cout << '\n';
    }
}

} // namespace jets
namespace moments {

using LL = int64_t;
using W = __int128;
using Key = uint32_t;
using U64 = uint64_t;
struct Item {
  U64 key;
  LL value;
};
struct Line {
  int begin, end;
  W one;
  LL peak;
};
struct Side {
  vector<Item> data;
  array<Line, 4096> rows{};
  vector<Key> active;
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
template <class T> void read1(ifstream &f, T &x) {
  f.read((char *)&x, sizeof(x));
  assert(f);
}
array<int, 8> maxima{};
int lowSize;
void ingest(ifstream &f, Side &s, LL n, LL &peak, array<int, 8> &deg) {
  s.data.resize(n);
  f.read((char *)s.data.data(), n * sizeof(Item));
  assert(f);
  int state = -1;
  for (int i = 0; i < n; ++i) {
    auto [x, v] = s.data[i];
    assert(x < (U64(1) << 32) && v > INT64_MIN);
    int h = x & 4095;
    if (h != state) {
      assert(!s.rows[h].end);
      state = h;
      s.rows[h].begin = i;
      s.active.push_back(h);
    }
    s.rows[h].end = i + 1;
    peak = max(peak, abs(v));
    for (int j = 0; j < 8; ++j)
      deg[j] = max(deg[j], int((x >> (4 * j)) & 15));
  }
}
// Compute absolute row bounds before packing the five unmarked powers.
void convert(Side &s) {
  for (auto h : s.active) {
    auto &p = s.rows[h];
    for (int i = p.begin; i < p.end; ++i) {
      auto a = abs(s.data[i].value);
      p.one += a;
      p.peak = max(p.peak, a);
    }
  }
  for (auto &it : s.data) {
    int code = 0;
    for (int j = 3; j <= 7; ++j)
      code = code * (maxima[j] + 1) + ((it.key >> (4 * j)) & 15);
    it.key = code;
  }
}
vector<Pair> readall(const char *path, U64 &work) {
  ifstream f(path, ios::binary);
  LL n;
  read1(f, n);
  assert(n > 0 && n < 1000);
  vector<Pair> list(n);
  for (auto &t : list) {
    read1(f, t.weight);
    LL p, q;
    read1(f, p);
    read1(f, q);
    assert(p > 0 && p < INT32_MAX && q > 0 && q < INT32_MAX);
    work += p * q;
    LL a = 0, b = 0;
    array<int, 8> x{}, y{};
    ingest(f, t.P, p, a, x);
    ingest(f, t.Q, q, b, y);
    for (int k = 0; k < 8; ++k)
      maxima[k] = max(maxima[k], x[k] + y[k]);
    LL r = 1, s = 1;
    // Spread the positive integer moment weight across the two input rows.
    W w = t.weight;
    assert(w > 0);
    for (LL z = 2; z < 10000 && w > 1; ++z)
      while (w % z == 0) {
        if (W(a) * r * z < INT64_MAX)
          r *= z;
        else if (W(b) * s * z < INT64_MAX)
          s *= z;
        else
          break;
        w /= z;
      }
    assert(w == 1);
    for (auto &it : t.P.data)
      it.value *= r;
    for (auto &it : t.Q.data)
      it.value *= s;
  }
  lowSize = 1;
  for (int j = 0; j < 8; ++j) {
    assert(maxima[j] < 16);
    if (j >= 3)
      lowSize *= maxima[j] + 1;
  }
  assert(f.peek() == EOF);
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
        const int key = Q[j].key;
        const Num v = Q[j].value;
        o0[key] += w0 * v;
        o1[key] += w1 * v;
        o2[key] += w2 * v;
        o3[key] += w3 * v;
      }
    }
    for (; i < a; ++i) {
      Num *__restrict out = dst + P[i].key;
      LL w = P[i].value;
      for (int j = k; j < last; ++j)
        out[Q[j].key] += Num(w) * Q[j].value;
    }
  }
}
template <class Num> U64 run(vector<Pair> &pairs, int h, Num *dst) {
  U64 work = 0;
  for (const auto &z : pairs)
    for (int p : z.P.active) {
      if ((p & 15) > (h & 15) || (p & 240) > (h & 240) || p > h)
        continue;
      int l = z.P.rows[p].begin, r = z.P.rows[p].end, a = z.Q.rows[h - p].begin,
          b = z.Q.rows[h - p].end;
      if (a == b)
        continue;
      work += U64(r - l) * (b - a);
      mult(dst, z.P.data.data() + l, r - l, z.Q.data.data() + a, b - a);
    }
  return work;
}

W common;
// Return an odd divisor proved common to the entire marked-power slice.
// Zero requests the signed 128-bit convolution.
W factor(const vector<Pair> &pairs, int h) {
  W bound = 0;
  for (const auto &z : pairs)
    for (int p : z.P.active) {
      if ((p & 15) > (h & 15) || (p & 240) > (h & 240) || p > h)
        continue;
      const auto &a = z.P.rows[p], &b = z.Q.rows[h - p];
      bound += min(a.one * b.peak, b.one * a.peak);
    }
  LL d = 1;
  for (int j = 0; j < 3; ++j) {
    LL n = 1;
    for (LL k = 2; k <= 1 + ((h >> (4 * j)) & 15); ++k)
      n = lcm(n, k);
    d *= n;
  }
  W f = common / gcd(LL(common % d), d);
  while (!(f & 1))
    f /= 2;
  return bound / f <= INT64_MAX ? f : W(0);
}
void convolve(int argc, char **argv) {
  assert(argc == 5);
  for (const char *p = argv[4]; *p; ++p)
    common = common * 10 + (*p - '0');
  assert(common > 0);

  U64 expected = 0;
  auto pairs = readall(argv[1], expected);
  vector<U64> low(lowSize);
  for (int t = 0; t < lowSize; ++t) {
    int z = t;
    U64 code = 0;
    for (int j = 7; j >= 3; --j) {
      code |= U64(z % (maxima[j] + 1)) << (8 * j);
      z /= maxima[j] + 1;
    }
    low[t] = code;
  }
  int jobs = atoi(argv[3]);
  assert(jobs > 0);
  vector<int> order;
  for (int i = 0; i <= maxima[0]; ++i)
    for (int j = 0; j <= maxima[1]; ++j)
      for (int k = 0; k <= maxima[2]; ++k)
        order.push_back(i + 16 * j + 256 * k);
  auto score = [](int h) {
    int x = 0;
    for (int j = 0; j < 3; ++j) {
      int d = int((h >> (4 * j)) & 15) - 6;
      x += d * d;
    }
    return x;
  };
  sort(order.begin(), order.end(),
       [&](int x, int y) { return score(x) < score(y); });

  atomic<int> next = 0;
  atomic<U64> count = 0, records = 0;
  mutex lock;
  ofstream out(argv[2], ios::binary);
  auto worker = [&]() {
    vector<W> dst(lowSize);
    vector<U64> fast(lowSize);
    vector<Output> result;
    while (true) {
      int step = next++;
      if (step >= int(order.size()))
        break;
      int h = order[step];
      W f = factor(pairs, h);
      U64 todo;
      if (f) {
        fill(fast.begin(), fast.end(), 0);
        todo = run(pairs, h, fast.data());
        // Six Newton steps lift the inverse of the odd factor from 1 to 64
        // bits.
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
      U64 high = (h & 15) + ((h & 240) << 4) + ((h & 3840) << 8);
      result.clear();
      for (int z = 0; z < lowSize; ++z)
        if (dst[z])
          result.push_back({high + low[z], LL(dst[z]), LL(dst[z] >> 64)});
      lock_guard<mutex> guard(lock);
      out.write((const char *)result.data(), sizeof(Output) * result.size());
      assert(out);
      count += todo;
      records += result.size();
    }
  };
  vector<thread> pool;
  for (int j = 0; j < jobs; ++j)
    pool.emplace_back(worker);
  for (auto &t : pool)
    t.join();
  out.close();
  assert(out && count == expected);
  cout << records << endl;
}

} // namespace moments
namespace points {

struct Item {
  array<unsigned char, 8> k;
  uint64_t lo;
  int64_t hi;
};
static_assert(sizeof(Item) == 24);
void evaluate(int argc, char **argv) {
  assert(argc == 18);
  ifstream in(argv[1], ios::binary);
  assert(in);
  static_assert(sizeof(long) == 8);
  using B = mpz_class;
  B sums[2];
  array<array<array<mpz_class, 4096>, 3>, 2> P{};
  for (int j = 0; j < 2; ++j)
    for (int m = 0; m < 3; ++m)
      for (int k = 0; k < 4096; ++k) {
        B p = 1;
        for (int i = 0; i < 8; ++i)
          if (i % 3 == m) {
            int a = (k >> (i / 3 * 4)) & 15;
            for (int n = 0; n < a; ++n)
              p *= atoi(argv[2 + j * 8 + i]);
          }
        P[j][m][k] = p;
      }
  vector<Item> buf(1 << 15);
  B v;
  uint64_t n = 0;
  while (in.read((char *)buf.data(), buf.size() * 24) || in.gcount()) {
    int l = in.gcount() / 24;
    assert(l * 24 == in.gcount());
    n += l;
    for (int j = 0; j < l; ++j) {
      const auto &z = buf[j];
      v = long(z.hi);
      v <<= 64;
      v += static_cast<unsigned long>(z.lo);
      int p[3] = {};
      for (int i = 0; i < 8; ++i) {
        assert(z.k[i] < 16);
        p[i % 3] |= int(z.k[i]) << (i / 3 * 4);
      }
      for (int k = 0; k < 2; ++k) {
        auto &pow = P[k];
        sums[k] += v * pow[0][p[0]] * pow[1][p[1]] * pow[2][p[2]];
      }
    }
  }
  assert(in.eof() && n > 0);
  cout << n << " " << sums[0] << " " << sums[1] << endl;
}

} // namespace points

int main(int argc, char **argv) {
  static_assert(std::endian::native == std::endian::little);
  assert(argc > 1);
  string cmd = argv[1];
  if (cmd == "jets")
    jets::interpolate();
  else if (cmd == "moments")
    moments::convolve(argc - 1, argv + 1);
  else if (cmd == "points")
    points::evaluate(argc - 1, argv + 1);
  else
    return 1;
}
