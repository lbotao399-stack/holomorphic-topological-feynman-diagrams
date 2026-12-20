// Independent vector-valued determinant contractions for the one-form
// comparison. Compile with -ftrapv. Outputs are numerators with the denominator
// of the selected primitive.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

using Int = std::int64_t;
using Vec = std::array<Int, 5>;
struct Wave {
  Vec p{}, u{};
};
using Input = std::vector<Wave>;
using Map = std::array<int, 6>;

Vec add(Vec a, const Vec &b, Int scale = 1) {
  for (int i = 0; i < 5; i++)
    a[i] += scale * b[i];
  return a;
}
Int dot(const Vec &a, const Vec &b) {
  Int r = 0;
  for (int i = 0; i < 5; i++)
    r += a[i] * b[i];
  return r;
}
Vec total(const Input &args) {
  Vec r{};
  for (auto &w : args)
    r = add(r, w.p);
  return r;
}

Int det(std::array<Vec, 5> a, int n) {
  Int prev = 1, sign = 1;
  for (int i = 0; i + 1 < n; i++) {
    int k = i;
    while (k < n && !a[k][i])
      k++;
    if (k == n)
      return 0;
    if (k != i)
      std::swap(a[k], a[i]), sign = -sign;
    for (int j = i + 1; j < n; j++)
      for (int l = i + 1; l < n; l++) {
        Int num = a[j][l] * a[i][i] - a[j][i] * a[i][l];
        assert(num % prev == 0);
        a[j][l] = num / prev;
      }
    prev = a[i][i];
  }
  return sign * a[n - 1][n - 1];
}
Vec dual(const std::array<Vec, 5> &rows) {
  Vec v{};
  for (int i = 0; i < 5; i++) {
    auto m = rows;
    m[4][i] = 1;
    v[i] = det(m, 5);
  }
  return v;
}

Vec j4(const Input &args) {
  assert(args.size() == 4);
  std::array<Vec, 5> rows{}, pair{};
  for (int i = 0; i < 4; i++) {
    rows[i] = args[i].p;
    for (int k = 0; k < 4; k++)
      pair[i][k] = dot(args[i].p, args[k].u);
  }
  Int d = det(pair, 4);
  return d ? add({}, dual(rows), d) : Vec{};
}

struct Term {
  Map f;
  int scale;
};
std::vector<Term> terms[128][128];
Int denominator;

int move_mask(int mask, const Map &p, int &sign) {
  int result = 0;
  for (int i = 0; i < 6; i++)
    if (mask >> i & 1) {
      if (__builtin_popcount(result >> (p[i] + 1)) % 2)
        sign = -sign;
      result |= 1 << p[i];
    }
  return result | (mask & 64);
}

// Decode just the first 81 closed-pair columns from the Ward certificate.
// Label 6 is fixed. Its momentum is minus the total of the six vectors.
void ward(int count) {
  std::mt19937 generator(6365);
  int last = -1;
  for (int row = 0; row < count; row++) {
    int serial, w;
    std::cin >> serial >> w;
    assert(std::cin && serial > last && serial < 10000);
    Map f{};
    int x = 0, y = 0;
    while (last < serial) {
      for (;;) {
        int marked = generator() % 2;
        int bits[2] = {};
        bits[marked] = 64;
        std::array<int, 14> bag{0, 0, 1, 1, 2, 2, 3,
                                3, 4, 4, 5, 5, 6, int(generator() % 7)};
        for (int i = 14; i; i--) {
          int q = generator() % i;
          std::swap(bag[i - 1], bag[q]);
        }
        bool good = true;
        for (int i = 0; i < 6; i++) {
          f[i] = bag[i];
          if (f[i] == i)
            good = false;
        }
        if (!good)
          continue;
        int k = 6;
        for (int i = 0; i < 2; i++)
          for (int j = 0; j < (i == marked ? 3 : 5); j++) {
            int bit = 1 << bag[k++];
            if (bits[i] & bit)
              good = false;
            bits[i] |= bit;
          }
        if (!good)
          continue;
        x = bits[1 - marked];
        y = bits[marked];
        break;
      }
      last++;
    }
    assert(__builtin_popcount(x) == 5 && __builtin_popcount(y) == 4);
    for (int i = 0; i < 7; i++)
      assert(((x >> i) & 1) + ((y >> i) & 1) +
                 std::count(f.begin(), f.end(), i) >=
             2);
    Map p = {0, 1, 2, 3, 4, 5};
    do {
      int sign = 1;
      move_mask(63, p, sign);
      int a = move_mask(x, p, sign), b = move_mask(y, p, sign);
      Map g{};
      for (int i = 0; i < 6; i++)
        g[p[i]] = f[i] == 6 ? 6 : p[f[i]];
      if (w)
        terms[a][b].push_back({g, w * sign});
    } while (std::next_permutation(p.begin(), p.end()));
  }
}

bool use_ward = false;
void read() {
  int rows;
  std::cin >> rows >> denominator;
  if (rows < 0) {
    use_ward = true;
    ward(-rows);
    return;
  }
  for (int l = 0; l < rows; l++) {
    int id, x, y, lo, hi, size, coeff;
    std::cin >> id >> x >> y >> lo >> hi >> size >> coeff;
    assert(std::cin && __builtin_popcount(x) == 5 &&
           __builtin_popcount(y) == 4);
    Map p = {0, 1, 2, 3, 4, 5}, f{}, count{};
    for (int i = 0; i < 6; i++) {
      int &part = i < 3 ? lo : hi;
      f[i] = part % 6;
      part /= 6;
      assert(f[i] != i);
      count[f[i]]++;
    }
    for (int i = 0; i < 6; i++)
      assert(count[i] + ((x >> i) & 1) + ((y >> i) & 1) >= 2);
    int stabilizer = 0;
    do {
      int s = 1;
      move_mask(63, p, s);
      int a = move_mask(x, p, s), b = move_mask(y, p, s);
      Map g{};
      for (int i = 0; i < 6; i++)
        g[p[i]] = p[f[i]];
      if (a == x && b == y && g == f) {
        assert(s == 1);
        stabilizer++;
      }
      terms[a][b].push_back({g, coeff * s * size});
    } while (std::next_permutation(p.begin(), p.end()));
    assert(stabilizer * size == 720);
  }
}

Vec p6(const Input &args) {
  assert(args.size() == 6);
  Int pair[6][7]{};
  Vec extra = add({}, total(args), -1);
  for (int i = 0; i < 6; i++)
    for (int k = 0; k < 7; k++)
      pair[i][k] = dot(args[i].u, k == 6 ? extra : args[k].p);
  Int volume[128]{};
  Vec cross[128]{};
  const int limit = use_ward ? 128 : 64;
  for (int mask = 0; mask < limit; mask++) {
    int n = __builtin_popcount(mask);
    if (n < 4 || n > 5)
      continue;
    int j = 0;
    std::array<Vec, 5> rows{};
    for (int i = 0; i < 6; i++)
      if (mask >> i & 1)
        rows[j++] = args[i].p;
    if (mask & 64)
      rows[j++] = extra;
    if (n == 5)
      volume[mask] = det(rows, 5);
    else
      cross[mask] = dual(rows);
  }
  Vec r{};
  for (int a = 0; a < limit; a++)
    if (volume[a]) {
      for (int b = 0; b < limit; b++)
        if (cross[b] != Vec{}) {
          Int coeff = 0;
          for (auto &z : terms[a][b]) {
            auto &f = z.f;
            Int term = pair[0][f[0]] * pair[1][f[1]] * pair[2][f[2]];
            if (term)
              coeff += term * pair[3][f[3]] * pair[4][f[4]] * pair[5][f[5]] *
                       z.scale;
          }
          r = add(r, cross[b], coeff * volume[a]);
        }
    }
  if (!use_ward)
    for (auto &v : r) {
      assert(v % 720 == 0);
      v /= 720;
    }
  assert(dot(total(args), r) == 0);
  return r;
}

using Current = Vec (*)(const Input &);
Vec insert(const Input &args, int size, Current outer, Current inner) {
  Vec r{};
  int n = args.size();
  for (int mask = 0; mask < (1 << n); mask++)
    if (__builtin_popcount(mask) == size) {
      Input first, rest;
      int inversions = 0;
      for (int i = 0; i < n; i++) {
        if (mask >> i & 1) {
          inversions += rest.size();
          first.push_back(args[i]);
        } else
          rest.push_back(args[i]);
      }
      Vec u = inner(first);
      if (u == Vec{})
        continue;
      rest.insert(rest.begin(), Wave{total(first), u});
      r = add(r, outer(rest), inversions % 2 ? -1 : 1);
    }
  return r;
}

Vec lie(const Wave &x, const Wave &y) {
  return add(add({}, y.u, dot(x.u, y.p)), x.u, -dot(y.u, x.p));
}

void ce(const Input &args) {
  Vec out{};
  for (int i = 0; i < 7; i++) {
    Input others = args;
    others.erase(others.begin() + i);
    Wave image = {total(others), p6(others)};
    out = add(out, lie(args[i], image), i % 2 ? -1 : 1);
    for (int k = i + 1; k < 7; k++) {
      Input row = others;
      row[k - 1] = {add(args[i].p, args[k].p), lie(args[i], args[k])};
      // The fused slot stays in place k-1. Move it back with that parity.
      out = add(out, p6(row), i % 2 ? 1 : -1);
    }
  }
  assert(out == add({}, insert(args, 4, j4, j4), denominator));
  for (Int v : out)
    std::cout << v << ' ';
  std::cout << '\n';
}

#include "injectivity.hpp"

int main() {
  std::vector<witness::Test> scalar, current;
  read();
  int n;
  while (std::cin >> n) {
    assert(n == 6 || n == 7 || n == 9);
    Input args(n);
    for (auto &w : args) {
      for (Int &x : w.p)
        std::cin >> x;
      for (Int &x : w.u)
        std::cin >> x;
      assert(std::cin && !dot(w.p, w.u));
    }
    if (n == 7) {
      ce(args);
      current.emplace_back(args);
    } else if (n == 6) {
      p6(args);
      scalar.emplace_back(args);
    } else
      std::cout << insert(args, 4, p6, j4)[0] << ' '
                << insert(args, 6, j4, p6)[0] << '\n';
  }
  if (use_ward)
    return 0;
  witness::independent(6, 74, scalar);
  witness::independent(7, 358, current);
}
