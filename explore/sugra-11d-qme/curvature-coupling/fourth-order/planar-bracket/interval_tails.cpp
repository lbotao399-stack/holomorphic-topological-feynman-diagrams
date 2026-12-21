// Exact three-tail moments for interval_distinct.py.
// The first factor is the cleared determinant. Each later factor is an area.
// Every key packs the eight nonroot powers. The ninth follows by homogeneity.
#ifdef NDEBUG
#error Enable assertions for this replay
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Wide = __int128_t;
#ifdef BIG
using T = Wide;
#else
using T = long long;
#endif
using Key = uint32_t;
using Dim = array<int, 3>;
constexpr int n = 65536;
Wide ab(Wide i) { return i < 0 ? -i : i; }
string dec(Wide v) {
  if (v < 0)
    return "-" + dec(-v);
  if (v >= 10)
    return dec(v / 10) + char('0' + v % 10);
  return string(1, '0' + v);
}
int index(const Dim &d, int i, int j, int k) {
  return (i * d[1] + j) * d[2] + k;
}
int size3(const Dim &d) { return d[0] * d[1] * d[2]; }
struct Term {
  Dim s;
  int weight;
};
struct Group {
  Key id;
  vector<Term> h;
};
struct Poly {
  vector<Group> rows;
  Dim power = {0, 0, 0};
  int terms = 0;
  Key end = 0;
  void read(bool simple, array<int, 8> &deg) {
    int m;
    cin >> m;
    assert(cin && m > 0 && m <= 1000000);
    rows.resize(m);
    array<int, 8> hi{};
    Key prev = 0;
    for (auto &r : rows) {
      int z;
      cin >> r.id >> z;
      assert(cin && z > 0 && z <= 64);
      assert(&r == rows.data() || r.id > prev);
      prev = r.id;
      for (int i = 0; i < 8; ++i)
        hi[i] = max(hi[i], int((r.id >> (4 * i)) & 15));
      r.h.resize(z);
      end = max(end, r.id >> 16);
      terms += z;
      for (auto &t : r.h) {
        cin >> t.s[0] >> t.s[1] >> t.s[2] >> t.weight;
        assert(cin && (!simple || t.weight == 1 || t.weight == -1));
        for (auto a : t.s)
          assert(a >= 0 && a <= (simple ? 1 : 3));
        for (int i = 0; i < 3; ++i)
          power[i] = max(power[i], t.s[i]);
      }
    }
    for (int j = 0; j < 8; ++j) {
      deg[j] += hi[j];
      assert(deg[j] < 16);
    }
  }
};
struct Block {
  vector<int> ids;
  vector<T> c;
  void drop() {
    vector<int>().swap(ids);
    vector<T>().swap(c);
  }
};
// High four exponents index blocks. Low four index dense shape tensors
// inside each block. Compact zero tensors and measure the next addition bound.
struct Data {
  vector<Block> groups;
  Wide mx = 0;
  size_t count = 0;
  int end = 0;
  Dim dim;
  Data(Dim d) : groups(n), dim(d) {}
  void store(int high) {
    auto &x = groups[high];
    assert(x.c.size() == x.ids.size() * size3(dim));
    size_t dst = 0, r = 0;
    size_t m = size3(dim);
    for (auto id : x.ids) {
      Wide a = 0;
      for (size_t j = 0; j < m; ++j)
        a = max(a, ab(x.c[r * m + j]));
      if (a) {
        mx = max(mx, a);
        if (r != dst) {
          copy_n(x.c.data() + r * m, m, x.c.data() + dst * m);
          x.ids[dst] = id;
        }
        ++dst;
      }
      ++r;
    }
    x.ids.resize(dst);
    x.c.resize(dst * m);
    if (dst * 2 < r) {
      x.c.shrink_to_fit();
      x.ids.shrink_to_fit();
    }
    count += dst;
    if (dst)
      end = high;
  }
};
int lmax(int a) {
  int z = 1;
  for (int i = 1; i <= a; ++i)
    z = lcm(i, z);
  return z;
}
// Replace coefficients v_p by moments against the remaining powers q.
// Each axis multiplies by lcm(1,...,p_max+q_max+1)/(p+q+1).
struct Project {
  Dim in, out, scales;
  Wide weight = 1;
  vector<Wide> x, y;
  Project(Dim f, Dim t) : in(f), out(t), x(4096), y(4096) {
    for (int i = 0; i < 3; ++i) {
      scales[i] = lmax(in[i] + out[i] - 1);
      weight *= scales[i];
    }
  }
  void run(Block &z) {
    vector<T> v(z.ids.size() * size3(out));
    for (size_t m = 0; m < z.ids.size(); ++m) {
      const T *a = z.c.data() + m * size3(in);
      T *b = v.data() + m * size3(out);
      Dim d = in;
      copy_n(a, size3(d), x.begin());
      for (int h = 0; h < 3; ++h) {
        int col = 1;
        for (int j = h + 1; j < 3; ++j)
          col *= d[j];
        int row = size3(d) / (d[h] * col);
        fill_n(y.begin(), row * out[h] * col, Wide(0));
        for (int r = 0; r < row; ++r)
          for (int p = 0; p < d[h]; ++p)
            for (int s = 0; s < out[h]; ++s) {
              int weight = scales[h] / (p + s + 1);
              for (int j = 0; j < col; ++j)
                y[(r * out[h] + s) * col + j] +=
                    weight * x[(r * d[h] + p) * col + j];
            }
        d[h] = out[h];
        x.swap(y);
      }
      for (int j = 0; j < size3(out); ++j) {
        if (ab(x[j]) > numeric_limits<T>::max())
          exit(42);
        b[j] = x[j];
      }
    }
    z.c.swap(v);
  }
};
// Multiplication by a monomial shifts the destination in coefficient
// coordinates and shifts the source after projection to the moment basis.
template <bool grow>
void addrow(const T *__restrict a, T *__restrict b, const Dim &src,
            const Dim &to, const Term &t) {
  auto s = t.s;
  const Dim &side = grow ? src : to;
  const int w = side[2], sy = src[1] * src[2], ty = to[1] * to[2];
  if constexpr (grow)
    b += index(to, s[0], s[1], s[2]);
  else
    a += index(src, s[0], s[1], s[2]);
  for (int i = 0; i < side[0]; ++i) {
    for (int j = 0; j < side[1]; ++j) {
      const T *c = a + i * sy + j * src[2];
      T *d = b + i * ty + j * to[2];
      if (t.weight > 0) {
        for (int k = 0; k < w; ++k)
          d[k] += c[k];
      } else {
        for (int k = 0; k < w; ++k)
          d[k] -= c[k];
      }
    }
  }
}
template <bool grow>
Data step(Data &old, const Poly &pol, Dim now, Dim after, bool integrate) {
  auto src = old.dim;
  Data z(after);
  Project op(now, after);
  // Each area coefficient has absolute value one. Retry in wide
  // arithmetic if the absolute addition bound exceeds the word size.
  if (old.mx > numeric_limits<T>::max() / pol.terms)
    exit(42);
  if (integrate)
    assert(old.mx <=
           numeric_limits<Wide>::max() / pol.terms / size3(now) / op.weight);
  array<int, n> dest;
  array<uint64_t, n / 64> hit{};
  vector<pair<const Group *, Block *>> links;
  for (int h = 0; h <= int(old.end + pol.end); ++h) {
    links.clear();
    for (auto &g : pol.rows) {
      int hi = int(g.id >> 16), lo = g.id & 65535;
      if (hi > h || h - hi > old.end)
        continue;
      auto &x = old.groups[h - hi];
      if (x.ids.empty())
        continue;
      links.emplace_back(&g, &x);
      for (auto p : x.ids) {
        auto k = p + lo;
        hit[k >> 6] |= uint64_t(1) << (k & 63);
      }
    }
    if (!links.empty()) {
      auto &y = z.groups[h];
      for (int i = 0; i < n / 64; ++i)
        if (hit[i]) {
          auto u = hit[i];
          hit[i] = 0;
          while (u) {
            int idx = (i << 6) + countr_zero(u);
            u &= u - 1;
            dest[idx] = y.ids.size();
            y.ids.push_back(idx);
          }
        }
      auto m = size3(now), l = size3(src);
      y.c.resize(y.ids.size() * m);
      for (auto [g, x] : links) {
        int lo = g->id & 65535;
        const T *a = x->c.data();
        for (int p : x->ids) {
          T *b = y.c.data() + m * dest[p + lo];
          for (auto &t : g->h)
            addrow<grow>(a, b, src, now, t);
          a += l;
        }
      }
      if (integrate)
        op.run(y);
      z.store(h);
    }
    if (h >= int(pol.end))
      old.groups[h - pol.end].drop();
  }
  return z;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  constexpr int split = 4;
  array<Poly, 10> factors;
  array<int, 8> degree{};
  for (int i = 0; i < 10; ++i)
    factors[i].read(i > 0, degree);
  auto dims = [&](int a, int b) {
    Dim d{1, 1, 1};
    for (int i = a; i < b; i++)
      for (int j = 0; j < 3; ++j)
        d[j] += factors[i].power[j];
    return d;
  };
  for (auto x : dims(0, 10))
    assert(x <= 12);
  Wide scale = Project(dims(0, split + 1), dims(split + 1, 10)).weight;

  Data data(dims(0, 1));
  auto dim = data.dim;
  int len = size3(dim);
  for (auto &g : factors[0].rows) {
    auto &z = data.groups[g.id >> 16];
    z.ids.push_back(g.id & 65535);
    auto old = z.c.size();
    z.c.resize(old + len);
    for (auto &u : g.h)
      z.c[old + index(dim, u.s[0], u.s[1], u.s[2])] = u.weight;
  }
  for (int i = 0; i < n; ++i)
    if (!data.groups[i].ids.empty())
      data.store(i);
  for (int s = 1; s <= 9; ++s) {
    Dim a = dims(0, s + 1), b = dims(s + 1, 10);
    if (s <= split)
      data = step<true>(data, factors[s], a, s == split ? b : a, s == split);
    else
      data = step<false>(data, factors[s], b, b, false);
  }
  // The root beta factors are 27/(k(k-1)) and -1/k. The output
  // denominator is common to both channels.
  int mode = atoi(argv[2]);
  assert(mode == 0 || mode == 1);
  array<Wide, 512> check{};
  const Wide full = Wide(27720) * 27720 * 27720;
  assert(full % scale == 0);
  const Wide unit = 360360 * (full / scale);
  assert(data.count &&
         data.mx <= numeric_limits<Wide>::max() / 27 / unit / data.count);
  {
    ofstream file(argv[1], ios::binary);
    for (Key i = 0; i <= Key(data.end); ++i) {
      auto &z = data.groups[i];
      for (size_t j = 0; j < z.ids.size(); ++j) {
        Key k = (i << 16) + z.ids[j];
        Wide v = z.c[j];
        int power = 51, pos = 0;
        unsigned char row[24];
        for (int h = 0; h < 8; ++h) {
          row[h] = (k >> (4 * h)) & 15;
          power -= row[h];
          pos += (1 + h) * row[h];
        }
        assert(2 <= power && power <= 14 && pos < 512);
        assert(unit % (power * (power - 1)) == 0);
        v *= mode ? -unit / power : 27 * unit / (power * (power - 1));
        // Independent evaluation at nonroot lengths 2,4,...,256.
        check[pos] += v;
        for (int h = 0; h < 16; ++h)
          row[8 + h] = static_cast<unsigned char>(static_cast<__uint128_t>(v) >>
                                                  (8 * h));
        file.write(reinterpret_cast<char *>(row), sizeof row);
      }
    }
    file.close();
    assert(file);
    cout << data.count << " " << dec(scale * unit) << endl;
    for (auto v : check)
      cout << dec(v) << " ";
    cout << endl;
  }
}
