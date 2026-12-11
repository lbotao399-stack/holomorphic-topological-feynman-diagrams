// Eight exact 64-bit lanes implemented as two AVX2 vectors.
// Only instruction transport changes; vector_field.h owns field arithmetic.
#include <immintrin.h>
struct alignas(64) htk_eight_lanes { __m256i low, high; };
static inline htk_eight_lanes htk_set1(std::uint64_t x) {
    return {_mm256_set1_epi64x(x), _mm256_set1_epi64x(x)};
}
static inline htk_eight_lanes htk_zero() {
    return {_mm256_setzero_si256(), _mm256_setzero_si256()};
}
static inline htk_eight_lanes htk_load(const void *p) {
    const auto *q = static_cast<const __m256i *>(p);
    return {_mm256_load_si256(q), _mm256_load_si256(q + 1)};
}
static inline void htk_store(void *p, htk_eight_lanes x) {
    auto *q = static_cast<__m256i *>(p);
    _mm256_store_si256(q, x.low); _mm256_store_si256(q + 1, x.high);
}
static inline htk_eight_lanes htk_add(htk_eight_lanes a, htk_eight_lanes b) {
    return {_mm256_add_epi64(a.low,b.low), _mm256_add_epi64(a.high,b.high)};
}
static inline htk_eight_lanes htk_sub(htk_eight_lanes a, htk_eight_lanes b) {
    return {_mm256_sub_epi64(a.low,b.low), _mm256_sub_epi64(a.high,b.high)};
}
static inline htk_eight_lanes htk_and(htk_eight_lanes a, htk_eight_lanes b) {
    return {_mm256_and_si256(a.low,b.low), _mm256_and_si256(a.high,b.high)};
}
static inline htk_eight_lanes htk_mul32(htk_eight_lanes a, htk_eight_lanes b) {
    return {_mm256_mul_epu32(a.low,b.low), _mm256_mul_epu32(a.high,b.high)};
}
static inline htk_eight_lanes htk_shift(htk_eight_lanes a, int n) {
    const __m128i count=_mm_cvtsi32_si128(n);
    return {_mm256_srl_epi64(a.low,count), _mm256_srl_epi64(a.high,count)};
}
static inline __mmask8 htk_mask(__m256i low, __m256i high) {
    return _mm256_movemask_pd(_mm256_castsi256_pd(low))
        | (_mm256_movemask_pd(_mm256_castsi256_pd(high)) << 4);
}
static inline __mmask8 htk_equal(htk_eight_lanes a, htk_eight_lanes b) {
    return htk_mask(_mm256_cmpeq_epi64(a.low,b.low),
                    _mm256_cmpeq_epi64(a.high,b.high));
}
static inline __mmask8 htk_unequal(htk_eight_lanes a, htk_eight_lanes b) {
    return static_cast<__mmask8>(~htk_equal(a,b));
}
static inline __mmask8 htk_compare(htk_eight_lanes a, htk_eight_lanes b, int predicate) {
    // Flip the sign bit to realize unsigned order by signed AVX2 comparison.
    const __m256i flip=_mm256_set1_epi64x(INT64_MIN);
    const __mmask8 less=htk_mask(
        _mm256_cmpgt_epi64(_mm256_xor_si256(b.low,flip),_mm256_xor_si256(a.low,flip)),
        _mm256_cmpgt_epi64(_mm256_xor_si256(b.high,flip),_mm256_xor_si256(a.high,flip)));
    return predicate==_MM_CMPINT_LT ? less : static_cast<__mmask8>(~less);
}
static inline __m256i htk_select_mask(unsigned mask) {
    return _mm256_set_epi64x(mask&8 ? -1LL:0, mask&4 ? -1LL:0,
                            mask&2 ? -1LL:0, mask&1 ? -1LL:0);
}
static inline htk_eight_lanes htk_select(htk_eight_lanes a, __mmask8 mask, htk_eight_lanes b) {
    return {_mm256_blendv_epi8(a.low,b.low,htk_select_mask(mask)),
            _mm256_blendv_epi8(a.high,b.high,htk_select_mask(mask>>4))};
}
static inline htk_eight_lanes htk_mask_add(htk_eight_lanes source, __mmask8 mask,
                                          htk_eight_lanes a, htk_eight_lanes b) {
    return htk_select(source,mask,htk_add(a,b));
}
static inline htk_eight_lanes htk_mask_sub(htk_eight_lanes source, __mmask8 mask,
                                          htk_eight_lanes a, htk_eight_lanes b) {
    return htk_select(source,mask,htk_sub(a,b));
}
#define _mm512_set1_epi64 htk_set1
#define _mm512_setzero_si512 htk_zero
#define _mm512_load_si512 htk_load
#define _mm512_store_si512 htk_store
#define _mm512_add_epi64 htk_add
#define _mm512_sub_epi64 htk_sub
#define _mm512_and_si512 htk_and
#define _mm512_mul_epu32 htk_mul32
#define _mm512_srli_epi64 htk_shift
#define _mm512_cmpeq_epi64_mask htk_equal
#define _mm512_cmpneq_epi64_mask htk_unequal
#define _mm512_cmp_epu64_mask htk_compare
#define _mm512_mask_mov_epi64 htk_select
#define _mm512_mask_add_epi64 htk_mask_add
#define _mm512_mask_sub_epi64 htk_mask_sub
