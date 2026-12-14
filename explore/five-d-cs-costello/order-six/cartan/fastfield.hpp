#if defined(__AVX512F__) && !defined(ATLAS_SCALAR)
#include <immintrin.h>
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>

namespace {

int M = 3;
unsigned minus_inv;
struct retry {};
#if defined(__AVX512F__) && !defined(ATLAS_SCALAR)
using vec = __m512i;
struct F {
  vec v;
  static constexpr int count = 16;

  static unsigned reciprocal() {
    unsigned x = M;
    for (int j = 0; j < 5; j++)
      x *= 2u - M * x;
    return x;
  }
  static vec one(int a) { return _mm512_set1_epi32(a); }
  static int convert(int a) {
    return int((std::int64_t(a < 0 ? a + M : a) << 32) % M);
  }
  F(int a = 0) : v(one(convert(a))) {}
  explicit F(vec x) : v(x) {}
  static vec norm(vec x) {
    return _mm512_min_epu32(x, _mm512_sub_epi32(x, one(M)));
  }
  F operator+(F x) const { return F(norm(_mm512_add_epi32(v, x.v))); }
  F operator-(F x) const {
    return F(norm(_mm512_add_epi32(one(M), _mm512_sub_epi32(v, x.v))));
  }
  F operator*(F x) const {
    vec lo = _mm512_mul_epu32(v, x.v);
    vec hi =
        _mm512_mul_epu32(_mm512_srli_epi64(v, 32), _mm512_srli_epi64(x.v, 32));
    auto mul = [](vec a) {
      vec k = _mm512_mul_epu32(a, one(minus_inv));
      return _mm512_add_epi64(a, _mm512_mul_epu32(k, one(M)));
    };
    return F(norm(_mm512_mask_blend_epi32(
        0xaaaa, _mm512_srli_epi64(mul(lo), 32), mul(hi))));
  }
  F &operator+=(F x) { return *this = *this + x; }
  F &operator-=(F x) { return *this = *this - x; }
  bool nonzero() const {
    return _mm512_cmpneq_epi32_mask(v, _mm512_setzero_si512()) != 0;
  }
  F inverse() const {
    if (_mm512_cmpneq_epi32_mask(v, _mm512_setzero_si512()) != 0xffff)
      throw retry{};
    F a = *this, b = 1;
    for (int i = M - 2; i; i >>= 1, a = a * a)
      if (i & 1)
        b = b * a;
    return b;
  }
  void store(int *dst) const {
    _mm512_storeu_si512(dst, (*this * F(one(1))).v);
  }
  static F load(const int *src) {
    return F(_mm512_loadu_si512(src)) *
           F(one(int((std::uint64_t(-1) % M + 1) % M)));
  }
};

#else
// Portable check with ordinary residues and exact 64-bit products.
struct F {
  array<int, 16> v;
  static unsigned reciprocal() {
    unsigned x = M;
    for (int j = 0; j < 5; j++)
      x *= 2u - M * x;
    return x;
  }
  F(int x = 0) { v.fill(x < 0 ? M + x : x); }
  F operator+(F x) const {
    for (int i = 0; i < 16; i++) {
      x.v[i] += v[i];
      if (x.v[i] >= M)
        x.v[i] -= M;
    }
    return x;
  }
  F operator-(F x) const {
    for (int i = 0; i < 16; i++) {
      x.v[i] = v[i] - x.v[i];
      if (x.v[i] < 0)
        x.v[i] += M;
    }
    return x;
  }
  F operator*(F x) const {
    for (int i = 0; i < 16; i++)
      x.v[i] = uint64_t(v[i]) * x.v[i] % M;
    return x;
  }
  F &operator+=(F x) { return *this = *this + x; }
  F &operator-=(F x) { return *this = *this - x; }
  bool nonzero() const {
    return any_of(v.begin(), v.end(), [](int a) { return a != 0; });
  }
  F inverse() const {
    if (find(v.begin(), v.end(), 0) != v.end())
      throw retry{};
    F a = *this, b = 1;
    for (int i = M - 2; i; i >>= 1, a = a * a)
      if (i & 1)
        b = b * a;
    return b;
  }
  void store(int *dst) const { copy(v.begin(), v.end(), dst); }
  static F load(const int *src) {
    F f;
    copy_n(src, 16, f.v.begin());
    return f;
  }
};
#endif
} // namespace
