// Exact eight-lane arithmetic for primes 2^31-c, 1 <= c <= 32767.
#include <immintrin.h>
#if defined(__AVX512F__) && defined(__AVX512DQ__)
using lanes = __m512i;
#else
#include "avx2_compat.h"
using lanes = htk_eight_lanes;
#endif
static inline word mul(word a, word b, word prime) {
    const word mask = (word(1) << 31) - 1, c = (word(1) << 31) - prime;
    word value = a*b;
    value = (value & mask) + c*(value >> 31);
    value = (value & mask) + c*(value >> 31);
    return value >= prime ? value-prime : value;
}
#if defined(__AVX512F__) && defined(__AVX512DQ__)
static inline lanes vadd(lanes a, lanes b, lanes prime) {
    lanes value = _mm512_add_epi64(a,b);
    return _mm512_mask_sub_epi64(value,_mm512_cmp_epu64_mask(value,prime,_MM_CMPINT_NLT),value,prime);
}
static inline lanes vsub(lanes a, lanes b, lanes prime) {
    lanes value = _mm512_sub_epi64(a,b);
    return _mm512_mask_add_epi64(value,_mm512_cmp_epu64_mask(a,b,_MM_CMPINT_LT),value,prime);
}
static inline lanes vmul(lanes a, lanes b, lanes prime, lanes mask, lanes c) {
    // Each operand is below 2^31. Both fold multipliers are also below 2^31;
    // the unsigned 32-by-32 instruction therefore returns the entire product.
    lanes value = _mm512_mul_epu32(a,b);
    value = _mm512_add_epi64(_mm512_and_si512(value,mask),_mm512_mul_epu32(c,_mm512_srli_epi64(value,31)));
    value = _mm512_add_epi64(_mm512_and_si512(value,mask),_mm512_mul_epu32(c,_mm512_srli_epi64(value,31)));
    return _mm512_mask_sub_epi64(value,_mm512_cmp_epu64_mask(value,prime,_MM_CMPINT_NLT),value,prime);
}
#else
// All inputs to field operations are reduced below 2^31. After two folds,
// value is below 2p. Signed AVX2 comparisons therefore equal unsigned ones.
// Keep reduction masks in vector registers rather than roundtripping through
// the eight-bit pivot masks used by the matrix elimination.
static inline __m256i htk_reduce_half(__m256i value, __m256i prime) {
    const __m256i ge=_mm256_cmpgt_epi64(value,_mm256_sub_epi64(prime,_mm256_set1_epi64x(1)));
    return _mm256_sub_epi64(value,_mm256_and_si256(ge,prime));
}
static inline lanes vadd(lanes a, lanes b, lanes prime) {
    return {htk_reduce_half(_mm256_add_epi64(a.low,b.low),prime.low),
            htk_reduce_half(_mm256_add_epi64(a.high,b.high),prime.high)};
}
static inline lanes vsub(lanes a, lanes b, lanes prime) {
    return {_mm256_add_epi64(_mm256_sub_epi64(a.low,b.low),
                            _mm256_and_si256(_mm256_cmpgt_epi64(b.low,a.low),prime.low)),
            _mm256_add_epi64(_mm256_sub_epi64(a.high,b.high),
                            _mm256_and_si256(_mm256_cmpgt_epi64(b.high,a.high),prime.high))};
}
static inline __m256i htk_mul_half(__m256i a,__m256i b,__m256i prime,__m256i mask,__m256i c) {
    __m256i value=_mm256_mul_epu32(a,b);
    value=_mm256_add_epi64(_mm256_and_si256(value,mask),
                          _mm256_mul_epu32(c,_mm256_srli_epi64(value,31)));
    value=_mm256_add_epi64(_mm256_and_si256(value,mask),
                          _mm256_mul_epu32(c,_mm256_srli_epi64(value,31)));
    return htk_reduce_half(value,prime);
}
static inline lanes vmul(lanes a,lanes b,lanes prime,lanes mask,lanes c) {
    return {htk_mul_half(a.low,b.low,prime.low,mask.low,c.low),
            htk_mul_half(a.high,b.high,prime.high,mask.high,c.high)};
}
#endif
static lanes vpower(lanes value, word exponent, lanes prime, lanes mask, lanes c) {
    lanes result = _mm512_set1_epi64(1);
    while (exponent) {
        if (exponent & 1) result = vmul(result,value,prime,mask,c);
        value = vmul(value,value,prime,mask,c);
        exponent >>= 1;
    }
    return result;
}
