// Exact eight-lane arithmetic for primes 2^31-c, 1 <= c <= 32767.
#include <immintrin.h>
using lanes = __m512i;
static inline word mul(word a, word b, word prime) {
    const word mask = (word(1) << 31) - 1, c = (word(1) << 31) - prime;
    word value = a*b;
    value = (value & mask) + c*(value >> 31);
    value = (value & mask) + c*(value >> 31);
    return value >= prime ? value-prime : value;
}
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
static lanes vpower(lanes value, word exponent, lanes prime, lanes mask, lanes c) {
    lanes result = _mm512_set1_epi64(1);
    while (exponent) {
        if (exponent & 1) result = vmul(result,value,prime,mask,c);
        value = vmul(value,value,prime,mask,c);
        exponent >>= 1;
    }
    return result;
}
