// Exact degree-four exclusions for a signed product of two flow simplices.
// Row zero is the column-sum vector, rows 1...7 are the determinant test.
#include <algorithm>
#include <cassert>
#include <cstdint>
namespace strand {
using I = int64_t;
using W = __int128;
constexpr I D = 25401600; // (7*8*9*10)^2
struct Row {
  int x[7];
  I a, b, m2, m3, m4;
  void setup() {
    I p = 0, h = 0;
    a = b = 0;
    for (I t : x) {
      a += t;
      b += t * t;
      p += t * t * t;
      h += t * t * t * t;
    }
    m2 = a * a + b;
    m3 = a * (m2 + 2 * b) + 2 * p;
    m4 = a * m3 + 3 * b * m2 + 6 * p * a + 6 * h;
  }
  // Mixed moments of the two linear forms against exponential masses.
  I two_two(const Row &y) const {
    I d = 0, p = 0, q = 0, h = 0;
    for (int i = 0; i < 7; i++) {
      I u = x[i], v = y.x[i], z = u * v;
      d += z;
      p += u * z;
      q += v * z;
      h += z * z;
    }
    return m2 * y.m2 + 4 * a * y.a * d + 2 * d * d + 4 * y.a * p + 4 * a * q +
           6 * h;
  }
};
struct Moments {
  I m1 = 0, m2 = 0, m3 = 0, m4 = 0;
  void get(const int (&C)[7][7]) {
    Row w[8] = {};
    for (int i = 0; i < 7; i++)
      for (int j = 0; j < 7; j++) {
        w[i + 1].x[j] = C[i][j];
        w[0].x[j] += C[i][j];
      }
    for (auto &v : w)
      v.setup();
    auto &s = w[0];
    m1 = s.a;
    m2 = s.m2;
    m3 = s.m3;
    m4 = s.m4;
    for (int i = 1; i < 8; i++) {
      auto &v = w[i];
      I d = 0, p = 0, h = 0;
      for (int j = 0; j < 7; j++) {
        I u = v.x[j], z = u * s.x[j];
        d += z;
        p += u * z;
        h += u * u * z;
      }
      m2 += v.m2;
      m3 += 3 * (s.a * v.m2 + 2 * v.a * d + 2 * p) + 2 * v.m3;
      m4 += 6 * s.two_two(v) + 9 * v.m4 +
            8 * (s.a * v.m3 + 3 * v.m2 * d + 6 * v.a * p + 6 * h);
      for (int j = 1; j < i; j++)
        m4 += 6 * v.two_two(w[j]);
    }
    m1 *= D / 49;
    m2 *= D / 3136;
    m3 *= 100;
  }

  I excluded() const {
    W A = W(m1) * m4 - W(m2) * m3;
    W B = W(m1) * m3 - W(m2) * m2;
    W M = W(m2) * m4 - W(m3) * m3;
    if (M <= 0)
      return 0;
    W p, q;
    if (B >= 0) {
      if (A < 0)
        return 0;
      p = A * m1 - B * m2;
      q = M * D;
    } else {
      // Locate the two real roots of M-Az+Bz^2 on a dyadic grid.
      auto radius = [&](int sign) {
        int l = 0, r = 4096;
        while (r - l > 1) {
          int j = (l + r) / 2;
          if (M * 4096 - sign * A * j * 64 + B * j * j > 0)
            l = j;
          else
            r = j;
        }
        return r;
      };
      W a = radius(-1), b = radius(1);
      W c = (4 * b + 2 * a) * b, d = 3 * b + a;
      W r = 64;
      p = c * a * a * r * m1 + (2 * c * a - d * a * a) * r * r * m2 +
          (c - 2 * d * a) * r * r * r * m3 - d * r * r * r * r * m4;
      q = D * b * b * (a + b) * (a + b) * (a + b);
    }
    assert(q > 0 && p <= q);
    return p > 0 ? I(1000000 * p / q) : 0;
  }
};
} // namespace strand
