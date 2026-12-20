#pragma once
// Unit-coupling strict bracket on nine conserving waves, over F_251.
// Slots are odd transverse vectors followed by even one-form potentials.
#include <array>
#include <cassert>
#include <cstdint>
#include <istream>
#include <unordered_map>
#include <vector>

namespace waves {
using Vec = std::array<int, 5>;
using Word = std::uint32_t;
using State = std::unordered_map<Word, int>;
inline int mod(std::int64_t v) {
  int r = int(v % 251);
  return r < 0 ? 251 + r : r;
}
inline int dot(const Vec &x, const Vec &y) {
  std::int64_t v = 0;
  for (int k = 0; k < 5; ++k)
    v += std::int64_t(x[k]) * y[k];
  return mod(v);
}
inline bool nonzero(const Vec &x) {
  for (int a : x)
    if (mod(a))
      return true;
  return false;
}
struct Row {
  int w;
  std::array<Vec, 9> p, u;
};
inline bool read(std::istream &in, Row &r) {
  if (!(in >> r.w))
    return false;
  assert(0 < r.w && r.w <= 9 && (r.w & 1));
  Vec total{};
  for (int i = 0; i < 9; ++i) {
    for (int j = 0; j < 5; ++j) {
      std::int64_t t;
      in >> t;
      assert(in);
      r.p[i][j] = mod(t);
      total[j] += r.p[i][j];
    }
    for (int &v : r.u[i]) {
      std::int64_t t;
      in >> t;
      assert(in);
      v = mod(t);
    }
    assert(nonzero(r.p[i]));
    assert(i >= 9 - r.w || !dot(r.p[i], r.u[i]));
  }
  assert(!nonzero(total));
  return true;
}
inline int orientation(const std::array<int, 5> &ord) {
  int v = 1;
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < i; ++j) {
      if (ord[i] == ord[j])
        return 0;
      if (ord[i] < ord[j])
        v = -v;
    }
  return v;
}
inline Vec wedge(const Vec &a, const Vec &b, const Vec &c, const Vec &d) {
  // Components of (a wedge b wedge c wedge d)^sharp.
  Vec out{};
  for (int i = 0; i < 5; ++i)
    if (a[i])
      for (int j = 0; j < 5; ++j)
        if (b[j] && j != i)
          for (int k = 0; k < 5; ++k)
            if (c[k] && k != i && k != j)
              for (int l = 0; l < 5; ++l)
                if (d[l] && l != i && l != j && l != k) {
                  int h = 10 - i - j - k - l;
                  out[h] =
                      mod(out[h] + std::int64_t(orientation({h, i, j, k, l})) *
                                       a[i] * b[j] * c[k] * d[l]);
                }
  return out;
}
struct Piece {
  std::array<Vec, 8> p, u;
  bool form[8];
  void expand_into(State &z, int k, Word word, int value) const {
    if (k == 8) {
      z.emplace(word, value);
      return;
    }
    for (int b = 0; b < 5; ++b)
      if (int x = mod(u[k][b])) {
        Word v = Word(b + (form[k] ? 5 : 0));
        expand_into(z, k + 1, word | (v << (4 * k)), mod(value * x));
      }
  }
  State expand() const {
    State z;
    expand_into(z, 0, 0, 1);
    return z;
  }
};
inline std::vector<Piece> collapse(const Row &r) {
  std::vector<Piece> out;
  const int n = 9 - r.w;
  for (int i = 0; i < 9; ++i)
    for (int j = i + 1; j < 9; ++j) {
      Piece z{};
      for (int l = 0; l < 5; ++l)
        z.p[0][l] = mod(r.p[i][l] + r.p[j][l]);
      if (!nonzero(z.p[0]))
        continue;
      if (i >= n) {
        z.u[0] = wedge(r.p[i], r.u[i], r.p[j], r.u[j]);
      } else {
        const int a = dot(r.p[j], r.u[i]);
        const int b = dot(j < n ? r.p[i] : r.u[j], j < n ? r.u[j] : r.u[i]);
        // Minus the vector bracket, or minus contraction into the field
        // strength.
        z.form[0] = j >= n;
        const int sign = ((j < n ? i + j - 1 : i) & 1) ? -1 : 1;
        for (int l = 0; l < 5; ++l) {
          const int x = j < n ? r.u[i][l] : r.p[j][l];
          z.u[0][l] = mod(sign * (b * x - a * r.u[j][l]));
        }
      }
      if (!nonzero(z.u[0]))
        continue;
      if (!z.form[0])
        assert(!dot(z.p[0], z.u[0]));
      int k = 1;
      for (int h = 0; h < 9; ++h)
        if (h != i && h != j) {
          z.p[k] = r.p[h];
          z.u[k] = r.u[h];
          z.form[k] = h >= n;
          ++k;
        }
      assert(k == 8);
      out.push_back(z);
    }
  return out;
}
} // namespace waves
