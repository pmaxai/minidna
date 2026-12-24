/* See rows.h. */
#include "rows.h"
#include "genome.h"
#include "util.h"
#include <string.h>

#define ALWAYS_INLINE static inline __attribute__((always_inline))

#define VEC 64
#define WORD uint32_t
#define LANES 16
#define NAME(x) narrow64_##x /* up to 32 letters */
#include "rows_template.h"
#undef VEC
#undef WORD
#undef LANES
#undef NAME
#define VEC 64
#define WORD uint64_t
#define LANES 8
#define NAME(x) wide64_##x /* up to 64 letters */
#include "rows_template.h"
#undef VEC
#undef WORD
#undef LANES
#undef NAME
#define VEC 32
#define WORD uint32_t
#define LANES 16
#define NAME(x) narrow32_##x
#include "rows_template.h"
#undef VEC
#undef WORD
#undef LANES
#undef NAME
#define VEC 32
#define WORD uint64_t
#define LANES 8
#define NAME(x) wide32_##x
#include "rows_template.h"
#undef VEC
#undef WORD
#undef LANES
#undef NAME

typedef uint32_t (*CompareFn)(const Rows *const *r, const int64_t *at, const int64_t *errors, int64_t n, const uint8_t *packed);
#define COMPILE_ONE(NAME, TARGET, LAYOUT, ALIKE)                                                                       \
    TARGET static uint32_t NAME(const Rows *const *r, const int64_t *at, const int64_t *errors, int64_t n, const uint8_t *packed) { \
        return LAYOUT(r, at, errors, n, packed, ALIKE);                                                           \
    }
/* compare_<processor>[8 lanes?][all rows the same?] */
#define COMPILE_FOR(SUFFIX, TARGET, VEC)                                                                                   \
    COMPILE_ONE(narrow_##SUFFIX, TARGET, narrow##VEC##_compare, false)                                                                \
    COMPILE_ONE(narrow_alike_##SUFFIX, TARGET, narrow##VEC##_compare, true)                                                           \
    COMPILE_ONE(wide_##SUFFIX, TARGET, wide##VEC##_compare, false)                                                                    \
    COMPILE_ONE(wide_alike_##SUFFIX, TARGET, wide##VEC##_compare, true)                                                               \
    static const CompareFn compare_##SUFFIX[2][2] = {{narrow_##SUFFIX, narrow_alike_##SUFFIX},                         \
                                                     {wide_##SUFFIX, wide_alike_##SUFFIX}};
COMPILE_FOR(plain, , 64)
#if defined(__x86_64__)
COMPILE_FOR(avx2, __attribute__((target("avx2,bmi2,popcnt"))), 32)

/* --- levels 3 and 4 --------------------------------------------------------- */
/* The same with fewer steps: masks picked by mask registers, or by a shuffle
 * if all rows are the same; and no cost until it can be low enough. The first
 * n letters can't reach row m with less than m - n errors, and at any place
 * the cost is the sum of the vertical steps: those up minus those down
 * (Hyyro 2003). No arrays with an alignment here: see word_filter.c. */
#include <immintrin.h>
#define WITH_512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2"), always_inline)) static inline
enum { PER_LOAD = 29 }; /* letters that 8 bytes surely hold from any letter on */

/* r[0..8)'s masks for A, C, G, T */
WITH_512 void load_masks(const Rows *const *r, __m512i mask[4]) {
    __m512i x[4];
    for (int i = 0; i < 4; i++)
        x[i] = _mm512_inserti64x4(_mm512_castsi256_si512(_mm256_loadu_si256((const __m256i *)(const void *)r[i]->high)),
                                  _mm256_loadu_si256((const __m256i *)(const void *)r[i + 4]->high), 1);
    /* x[i]: A C G T of row i, then of row i + 4 */
    __m512i ag01 = _mm512_unpacklo_epi64(x[0], x[1]), ct01 = _mm512_unpackhi_epi64(x[0], x[1]);
    __m512i ag23 = _mm512_unpacklo_epi64(x[2], x[3]), ct23 = _mm512_unpackhi_epi64(x[2], x[3]);
    const __m512i low = _mm512_setr_epi64(0, 1, 8, 9, 4, 5, 12, 13), high = _mm512_setr_epi64(2, 3, 10, 11, 6, 7, 14, 15);
    mask[0] = _mm512_permutex2var_epi64(ag01, low, ag23);
    mask[1] = _mm512_permutex2var_epi64(ct01, low, ct23);
    mask[2] = _mm512_permutex2var_epi64(ag01, high, ag23);
    mask[3] = _mm512_permutex2var_epi64(ct01, high, ct23);
}

/* At least 29 letters from at[0..8) on. */
WITH_512 __m512i load_text(const uint8_t *packed, __m512i at) {
    __m512i shift = _mm512_slli_epi64(_mm512_and_si512(at, _mm512_set1_epi64(3)), 1);
    return _mm512_srlv_epi64(_mm512_i64gather_epi64(_mm512_srli_epi64(at, 2), packed, 1), shift);
}

/* The set bits of every byte; then added up for 64 or 32 bits. Used once per comparison, so without the instruction that only level 4 has. */
WITH_512 __m512i count_bytes(__m512i x) {
    const __m512i low = _mm512_set1_epi8(15), number = _mm512_broadcast_i32x4(_mm_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4));
    return _mm512_add_epi8(_mm512_shuffle_epi8(number, _mm512_and_si512(x, low)), _mm512_shuffle_epi8(number, _mm512_and_si512(_mm512_srli_epi16(x, 4), low)));
}
WITH_512 __m512i count_epi64(__m512i x) { return _mm512_sad_epu8(count_bytes(x), _mm512_setzero_si512()); }
WITH_512 __m512i count_epi32(__m512i x) { return _mm512_madd_epi16(_mm512_maddubs_epi16(count_bytes(x), _mm512_set1_epi8(1)), _mm512_set1_epi16(1)); }

#define WIDE(op) _mm512_##op##_epi64
#define NARROW(op) _mm512_##op##_epi32
/* One letter: e says which rows match it. See rows_template.h. 0xf6: (a ^ b) | c, 0xf1: a | ~(b | c) */
#define STEP(OP, BITS, e, counted)                                                                                     \
    __m512i xv = _mm512_or_si512(e, mv);                                                                               \
    __m512i xh = _mm512_ternarylogic_epi64(pv, OP(add)(_mm512_and_si512(e, pv), pv), e, 0xbe);                         \
    __m512i ph = _mm512_ternarylogic_epi64(mv, xh, pv, 0xf1), mh = _mm512_and_si512(pv, xh);                           \
    if (counted) {                                                                                                     \
        cost = OP(add)(cost, OP(sub)(OP(srli)(ph, BITS - 1), OP(srli)(mh, BITS - 1)));                                 \
        found = _mm512_or_si512(found, cost);                                                                          \
    }                                                                                                                  \
    ph = OP(add)(ph, ph);                                                                                              \
    pv = _mm512_ternarylogic_epi64(OP(add)(mh, mh), xv, ph, 0xf1);                                                     \
    mv = _mm512_and_si512(ph, xv)
#define MATCHES(OP, e)                                                                                                 \
    __m512i e;                                                                                                         \
    if (alike) {                                                                                                       \
        e = OP(permutexvar)(text, a);                                                                                  \
    } else {                                                                                                           \
        const __auto_type c_or_t = OP##_TEST(text, one);                                                               \
        e = OP(mask_blend)(OP##_TEST(text, two), OP(mask_blend)(c_or_t, a, c), OP(mask_blend)(c_or_t, g, t));          \
    }                                                                                                                  \
    text = OP(srli)(text, 2)
#define WIDE_TEST _mm512_test_epi64_mask
#define NARROW_TEST _mm512_test_epi32_mask
#define BEGIN_COUNTING(OP, COUNT) cost = OP(sub)(OP(sub)(COUNT(pv), COUNT(mv)), limit)

WITH_512 uint32_t wide_512(const Rows *const *r, const int64_t *at, const int64_t *errors, int64_t n, const uint8_t *packed, bool alike) {
    int64_t begin = INT64_MAX, m[8];
    for (int i = 0; i < 8; i++) m[i] = r[i]->m, begin = min64(begin, m[i] - errors[i] - 1);
    const __m512i limit = _mm512_add_epi64(_mm512_loadu_si512(errors), _mm512_set1_epi64(1));
    __m512i mask[4], place = _mm512_loadu_si512(at), cost = _mm512_setzero_si512(), found = cost, mv = cost;
    const __m512i one = _mm512_set1_epi64(1), two = _mm512_set1_epi64(2);
    if (alike) mask[0] = mask[1] = mask[2] = mask[3] = _mm512_broadcast_i64x4(_mm256_loadu_si256((const __m256i *)(const void *)r[0]->high));
    else load_masks(r, mask);
    __m512i a = mask[0], c = mask[1], g = mask[2], t = mask[3];
    __m512i pv = _mm512_sllv_epi64(_mm512_set1_epi64(-1), _mm512_sub_epi64(_mm512_set1_epi64(64), _mm512_loadu_si512(m)));
    if (!begin) BEGIN_COUNTING(WIDE, count_epi64);
    for (int64_t j = 0; j < n;) {
        __m512i text = load_text(packed, _mm512_add_epi64(place, _mm512_set1_epi64(j)));
        int64_t end = min64(j + PER_LOAD, n);
        for (; j < min64(end, begin); j++) {
            MATCHES(WIDE, e);
            STEP(WIDE, 64, e, false);
            if (j + 1 == begin) BEGIN_COUNTING(WIDE, count_epi64);
        }
        for (; j < end; j++) {
            MATCHES(WIDE, e);
            STEP(WIDE, 64, e, true);
        }
    }
    return _mm512_movepi64_mask(found);
}

WITH_512 uint32_t narrow_512(const Rows *const *r, const int64_t *at, const int64_t *errors, int64_t n, const uint8_t *packed, bool alike) {
    int64_t begin = INT64_MAX;
    int32_t m[16], most[16];
    for (int i = 0; i < 16; i++) m[i] = (int32_t)r[i]->m, most[i] = (int32_t)errors[i] + 1, begin = min64(begin, m[i] - errors[i] - 1);
    const __m512i limit = _mm512_loadu_si512(most);
    const __m512i even = _mm512_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30), odd = _mm512_add_epi32(even, _mm512_set1_epi32(1));
    __m512i mask[4], first = _mm512_loadu_si512(at), second = _mm512_loadu_si512(at + 8);
    __m512i cost = _mm512_setzero_si512(), found = cost, mv = cost;
    const __m512i one = _mm512_set1_epi32(1), two = _mm512_set1_epi32(2);
    if (alike) { /* A C G T A C G T ... for a letter's number, whatever the next letter */
        mask[0] = _mm512_broadcast_i64x4(_mm256_loadu_si256((const __m256i *)(const void *)r[0]->high));
        mask[0] = mask[1] = mask[2] = mask[3] = _mm512_permutexvar_epi32(odd, mask[0]);
    } else {
        __m512i other[4];
        load_masks(r, mask), load_masks(r + 8, other);
        for (int i = 0; i < 4; i++) mask[i] = _mm512_permutex2var_epi32(mask[i], odd, other[i]); /* the upper halves */
    }
    __m512i a = mask[0], c = mask[1], g = mask[2], t = mask[3];
    __m512i pv = _mm512_sllv_epi32(_mm512_set1_epi32(-1), _mm512_sub_epi32(_mm512_set1_epi32(32), _mm512_loadu_si512(m)));
    if (!begin) BEGIN_COUNTING(NARROW, count_epi32);
    for (int64_t j = 0; j < n;) {
        __m512i x = load_text(packed, _mm512_add_epi64(first, _mm512_set1_epi64(j)));
        __m512i y = load_text(packed, _mm512_add_epi64(second, _mm512_set1_epi64(j)));
        for (int half = 0; half < 2; half++) { /* 16 letters, then 13 */
            __m512i text = _mm512_permutex2var_epi32(x, half ? odd : even, y);
            int64_t end = min64(j + (half ? PER_LOAD - 16 : 16), n);
            for (; j < min64(end, begin); j++) {
                MATCHES(NARROW, e);
                STEP(NARROW, 32, e, false);
                if (j + 1 == begin) BEGIN_COUNTING(NARROW, count_epi32);
            }
            for (; j < end; j++) {
                MATCHES(NARROW, e);
                STEP(NARROW, 32, e, true);
            }
        }
    }
    return _mm512_movepi32_mask(found);
}

#define TARGET_512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
COMPILE_ONE(narrow_avx512, TARGET_512, narrow_512, false)
COMPILE_ONE(narrow_alike_avx512, TARGET_512, narrow_512, true)
COMPILE_ONE(wide_avx512, TARGET_512, wide_512, false)
COMPILE_ONE(wide_alike_avx512, TARGET_512, wide_512, true)
static const CompareFn compare_avx512[2][2] = {{narrow_avx512, narrow_alike_avx512}, {wide_avx512, wide_alike_avx512}};

static const CompareFn (*const compare[CPU_LEVELS])[2] = {compare_plain, compare_plain, compare_avx2, compare_avx512, compare_avx512};
#else
static const CompareFn (*const compare[CPU_LEVELS])[2] = {compare_plain, compare_plain, compare_plain, compare_plain, compare_plain};
#endif

uint32_t rows_compare(const Rows *const *rows, const int64_t *at, const int64_t *errors, int lanes, int64_t n, const uint8_t *packed, int level) {
    bool alike = true;
    for (int i = 1; i < lanes; i++) alike &= rows[i] == rows[0];
    return compare[level][lanes == 8][alike](rows, at, errors, n, packed);
}
