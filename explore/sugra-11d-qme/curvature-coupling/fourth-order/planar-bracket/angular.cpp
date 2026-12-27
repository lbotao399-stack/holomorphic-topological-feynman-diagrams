// Exact collection over automorphisms and contraction of perimeter polynomials.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <gmpxx.h>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using Key = std::uint64_t;
using Triple = std::array<int, 3>;
using Rows = std::array<Triple, 3>;

constexpr int pack(int a, int b, int c) { return (a << 14) | (b << 7) | c; }
constexpr int axis(int code, int i) { return (code >> (14 - 7 * i)) & 127; }
constexpr int index(int a, int b, int c) { return (a << 10) | (b << 5) | c; }

int code(const Triple &r, const Triple &p) {
  return ((r[0] + r[1] + r[2]) << 15) | index(r[p[0]], r[p[1]], r[p[2]]);
}

Key canonical(const int *a, bool k33, int total) {
  Rows M;
  if (k33)
    M = {{{a[0], a[3], a[4]}, {a[1], a[5], a[7]}, {a[2], a[6], a[8]}}};
  else
    M = {{{a[1], a[2], a[5]}, {a[4], a[3], a[8]}, {a[7], a[6], a[0]}}};
  int best = -1;
  Key answer = 0;
  for (int t = 0; t <= int(k33); ++t) {
    if (t)
      for (int i = 1; i < 3; ++i)
        for (int j = 0; j < i; ++j)
          std::swap(M[i][j], M[j][i]);
    int low = 100;
    for (int j = 0; j < 2 + int(k33); ++j) {
      int sum = M[j][0] + M[j][1] + M[j][2];
      if (k33 ? sum >= total / 2 : sum <= total / 4)
        throw std::domain_error("nonintegrable star");
      low = std::min(low, sum);
    }
    if (low < best)
      continue;
    Triple p = {0, 1, 2};
    do {
      auto x = code(M[0], p), y = code(M[1], p), z = code(M[2], p);
      if (x > y)
        std::swap(x, y);
      if (k33) {
        if (y > z)
          std::swap(y, z);
        if (x > y)
          std::swap(x, y);
      }
      // Six bits for the row sum (at most 3 * 17), then
      // three five-bit powers. We never need the last row sum.
      Key k = (Key(x) << 42) | (Key(y) << 21) | (z & 32767);
      if (low > best || k < answer) {
        best = low;
        answer = k;
      }
    } while (std::next_permutation(p.begin(), p.end()));
  }
  return answer;
}

struct Monomial {
  int e;
  mpz_class c;
};
struct Star {
  std::vector<Monomial> terms;
  Triple high = {{0, 0, 0}};
  void append(int e, const mpz_class &v) {
    for (int j = 0; j < 3; ++j)
      high[j] = std::max(high[j], axis(e, j));
    terms.push_back({e, v});
  }
};
// Before adding packed indices we bound each axis by 18 * (number
// of stars) + 34 <= 88. No carry can cross the seven-bit fields.
struct Sum {
  std::vector<mpz_class> vals;
  std::vector<unsigned char> used;
  std::vector<int> keys;
  Sum() : vals(1 << 21), used(1 << 21) {}
  void clear() {
    for (auto e : keys) {
      vals[e] = 0;
      used[e] = 0;
    }
    keys.clear();
  }
  inline void add(int e, const mpz_class &x, const mpz_class &y) {
    if (!used[e]) {
      used[e] = 1;
      keys.push_back(e);
    }
    mpz_addmul(vals[e].get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
  }
  void add(const Star &star, const mpz_class &c) {
    for (auto &t : star.terms)
      add(t.e, c, t.c);
  }
  void add(const Star &star, const Sum &p) {
    for (auto e : p.keys)
      if (p.vals[e] != 0) {
        const auto &v = p.vals[e];
        for (auto &t : star.terms)
          add(e + t.e, v, t.c);
      }
  }
};
struct Collector {
  bool k33;
  int total;
  std::unordered_map<Key, mpz_class> bins;
  std::array<Star, 32768> stars;
  std::array<Star, 32768> direct;
  Collector(bool flag, int powers) : k33(flag), total(powers) {}
  void integrate(const char *f) {
    std::vector<Key> order;
    for (auto &v : bins)
      if (v.second != 0)
        order.push_back(v.first);
    std::sort(order.begin(), order.end());
    Sum s, t, out;
    for (size_t i = 0; i < order.size();) {
      auto a = order[i] >> 42;
      auto &A = stars[a & 32767];
      if (A.terms.empty())
        throw std::logic_error("missing star table");
      t.clear();
      do {
        auto b = order[i] >> 21;
        auto &B = stars[b & 32767];
        if (B.terms.empty())
          throw std::logic_error("missing star table");
        s.clear();
        do {
          auto k = order[i++];
          auto &C = (k33 ? stars : direct)[k & 32767];
          if (C.terms.empty())
            throw std::logic_error("missing star table");
          for (int j = 0; j < 3; ++j)
            if (A.high[j] + B.high[j] + C.high[j] >
                (1 + total / 4) * (2 + k33) + total / 2 - 1) {
              std::fprintf(
                  stderr, "axis %d A=%03llx B=%03llx C=%03llx highs %d %d %d\n",
                  j, (unsigned long long)(a & 32767),
                  (unsigned long long)(b & 32767),
                  (unsigned long long)(k & 32767), A.high[j], B.high[j],
                  C.high[j]);
              throw std::domain_error("outside the angular convergence bound");
            }
          s.add(C, bins.at(k));
        } while (i < order.size() && (order[i] >> 21) == b);
        t.add(B, s);
      } while (i < order.size() && (order[i] >> 42) == a);
      out.add(A, t);
    }
    std::ofstream file(f);
    for (auto e : out.keys)
      if (out.vals[e] != 0)
        file << axis(e, 0) << ' ' << axis(e, 1) << ' ' << axis(e, 2) << ' '
             << out.vals[e] << '\n';
    file.close();
    if (!file)
      throw std::runtime_error("failed to save angular polynomial");
  }
};
mpz_class read_number(const unsigned char *buf, int bytes) {
  mpz_class x;
  mpz_import(x.get_mpz_t(), bytes, -1, 1, 0, 0, buf);
  if (buf[bytes - 1] & 128)
    x -= (mpz_class(1) << (8 * bytes));
  return x;
}
} // namespace
extern "C" {
Collector *angular_new(int k33, int total) noexcept {
  if (total != 30 && total != 38 && total != 62 && total != 70)
    return nullptr;
  try {
    return new Collector(k33, total);
  } catch (...) {
    return nullptr;
  }
}
void angular_close(Collector *obj) { delete obj; }
long angular_size(Collector *obj) { return obj->bins.size(); }
long angular_add(Collector *obj, int n, const int *indices, const int *offsets,
                 int missing, int bytes, const unsigned char *buf, long length,
                 const char *scale) noexcept try {
  if (n < 0 || n > 8 || missing < 0 || missing > 8 || bytes < 1 ||
      bytes > 1024 || length < 0)
    return -1;
  unsigned mask = 1u << missing;
  for (int j = 0; j < n; ++j) {
    if (indices[j] < 0 || indices[j] > 8 || (mask & (1u << indices[j])))
      return -1;
    mask |= 1u << indices[j];
  }
  for (int j = 0; j < 9; ++j)
    if (offsets[j] < 0 || offsets[j] > obj->total / 4)
      return -1;
  long stride = n + bytes;
  if (length % stride)
    return -1;
  mpz_class factor(scale);
  for (long pos = 0; pos < length; pos += stride) {
    int a[9], h = obj->total;
    std::copy_n(offsets, 9, a);
    for (int j = 0; j < n; ++j)
      a[indices[j]] += buf[pos + j];
    for (int j = 0; j < 9; ++j)
      h -= a[j];
    a[missing] += h;
    for (int j = 0; j < 9; ++j)
      if (a[j] < 1 || a[j] > obj->total / 4)
        return -2;
    Key k = canonical(a, obj->k33, obj->total);
    int sm = 0;
    for (int j = 0; j < 3; ++j)
      for (int h = 0; h < 3; ++h)
        sm += (k >> (21 * j + 5 * h)) & 31;
    if (sm != obj->total)
      return -3;
    mpz_class v = read_number(buf + pos + n, bytes);
    if (factor == 1)
      obj->bins[k] += v;
    else
      mpz_addmul(obj->bins[k].get_mpz_t(), factor.get_mpz_t(), v.get_mpz_t());
  }
  return length / stride;
} catch (const std::domain_error &) {
  return -4;
} catch (...) {
  return -5;
}
void angular_tables(Collector *obj, int *flag) {
  for (auto &e : obj->bins)
    if (e.second != 0) {
      auto k = e.first;
      flag[(k >> 42) & 32767] = flag[(k >> 21) & 32767] = 1;
      flag[(k & 32767) + (obj->k33 ? 0 : 32768)] = 1;
    }
}
int angular_star(Collector *obj, int key, int a, int b, int c,
                 const char *coefficient) noexcept try {
  if (key < 0 || key >= 65536 || a < 0 || b < 0 || c < 0 || a >= 128 ||
      b >= 128 || c >= 128)
    return -1;
  auto &star = (key < 32768 ? obj->stars : obj->direct)[key & 32767];
  star.append(pack(a, b, c), mpz_class(coefficient));
  return 0;
} catch (...) {
  return -2;
}
int angular_integral(Collector *obj, const char *f) {
  try {
    obj->integrate(f);
    return 0;
  } catch (const std::exception &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  } catch (...) {
    return 2;
  }
}
}
