/* See sections.h. Myers' algorithm (JACM 1999) in 32 lanes of 16 bits, as in
 * rows_template.h. */
#include "sections.h"
#include "util.h"
#include <math.h>
#include <string.h>

typedef uint16_t Row __attribute__((vector_size(64)));
typedef uint64_t Eight __attribute__((vector_size(64)));
#define ALWAYS_INLINE static inline __attribute__((always_inline))

/* out[j][i]: the 16 bits j of in[i] */
ALWAYS_INLINE void columns(const uint64_t *in, Row out[4]) {
    uint16_t all[4][SECTION_LANES];
    for (int j = 0; j < 4; j++)
        for (int i = 0; i < SECTION_LANES; i++) all[j][i] = (uint16_t)(in[i] >> (16 * j));
    memcpy(out, all, sizeof all);
}

ALWAYS_INLINE uint32_t compare(const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors, int n) {
    const Row zero = {0};
    Row mask[4], letters[4], mv = zero, found = zero;
    columns(match, mask), columns(text, letters);
    Row count, most, cost, a = mask[0], for_one = a ^ mask[1], for_two = a ^ mask[2], for_both = for_one ^ mask[2] ^ mask[3];
    memcpy(&count, m, sizeof count), memcpy(&most, errors, sizeof most);
    Row pv = (zero + 0xffff) << (SECTION_LETTERS - count);
    cost = count - most - 1; /* top bit: found */
    for (int j = 0; j < n; j++) {
        Row now = letters[j / 8] >> (j % 8 * 2);
        Row one = -(now & 1), two = -(now >> 1 & 1);
        Row e = a ^ (for_one & one) ^ (for_two & two) ^ (for_both & one & two), xv = e | mv;
        Row xh = (((e & pv) + pv) ^ pv) | e;
        Row ph = mv | ~(xh | pv), mh = pv & xh;
        cost += (ph >> 15) - (mh >> 15);
        found |= cost;
        ph <<= 1;
        pv = mh << 1 | ~(xv | ph);
        mv = ph & xv;
    }
    uint32_t may = 0;
    for (int i = 0; i < SECTION_LANES; i++) may |= (uint32_t)(found[i] >> 15) << i;
    return may;
}

typedef uint32_t (*CompareFn)(const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors, int n);
#define COMPILE_FOR(NAME, TARGET)                                                                                      \
    TARGET static uint32_t NAME(const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors, int n) {      \
        return compare(match, text, m, errors, n);                                                                       \
    }
COMPILE_FOR(compare_plain, )
#if defined(__x86_64__)
COMPILE_FOR(compare_avx2, __attribute__((target("avx2,bmi2"))))

/* The same with fewer steps, masks picked by mask registers as in rows.c. No
 * arrays with an alignment here: see word_filter.c. */
#include <immintrin.h>
#define AVX512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
AVX512 ALWAYS_INLINE void columns_avx512(const uint64_t *in, __m512i out[4]) {
    const __m512i together = _mm512_broadcast_i32x4(_mm_setr_epi8(0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15));
    const __m512i order = _mm512_setr_epi32(0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15);
    __m512i x[4]; /* 128 bits per column */
    for (int i = 0; i < 4; i++) x[i] = _mm512_permutexvar_epi32(order, _mm512_shuffle_epi8(_mm512_loadu_si512(in + 8 * i), together));
    __m512i low01 = _mm512_shuffle_i64x2(x[0], x[1], 0x44), high01 = _mm512_shuffle_i64x2(x[0], x[1], 0xee);
    __m512i low23 = _mm512_shuffle_i64x2(x[2], x[3], 0x44), high23 = _mm512_shuffle_i64x2(x[2], x[3], 0xee);
    out[0] = _mm512_shuffle_i64x2(low01, low23, 0x88), out[1] = _mm512_shuffle_i64x2(low01, low23, 0xdd);
    out[2] = _mm512_shuffle_i64x2(high01, high23, 0x88), out[3] = _mm512_shuffle_i64x2(high01, high23, 0xdd);
}

AVX512 static uint32_t compare_avx512(const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors, int n) {
    __m512i mask[4], letters[4], mv = _mm512_setzero_si512(), found = mv, count = _mm512_loadu_si512(m);
    columns_avx512(match, mask), columns_avx512(text, letters);
    __m512i pv = _mm512_sllv_epi16(_mm512_set1_epi16(-1), _mm512_sub_epi16(_mm512_set1_epi16(SECTION_LETTERS), count));
    __m512i cost = _mm512_sub_epi16(count, _mm512_add_epi16(_mm512_loadu_si512(errors), _mm512_set1_epi16(1)));
    const __m512i a = mask[0], c = mask[1], g = mask[2], t = mask[3], one = _mm512_set1_epi16(1), two = _mm512_set1_epi16(2);
    for (int from = 0; from < n; from += 8) {
        __m512i now = letters[from / 8];
        for (int j = from; j < n && j < from + 8; j++, now = _mm512_srli_epi16(now, 2)) {
            __mmask32 c_or_t = _mm512_test_epi16_mask(now, one);
            __m512i e = _mm512_mask_blend_epi16(_mm512_test_epi16_mask(now, two), _mm512_mask_blend_epi16(c_or_t, a, c),
                                                _mm512_mask_blend_epi16(c_or_t, g, t));
            /* 0xbe: (a ^ b) | c, 0xf1: a | ~(b | c) */
            __m512i xv = _mm512_or_si512(e, mv);
            __m512i xh = _mm512_ternarylogic_epi64(pv, _mm512_add_epi16(_mm512_and_si512(e, pv), pv), e, 0xbe);
            __m512i ph = _mm512_ternarylogic_epi64(mv, xh, pv, 0xf1), mh = _mm512_and_si512(pv, xh);
            cost = _mm512_add_epi16(cost, _mm512_sub_epi16(_mm512_srli_epi16(ph, 15), _mm512_srli_epi16(mh, 15)));
            found = _mm512_or_si512(found, cost);
            ph = _mm512_add_epi16(ph, ph);
            pv = _mm512_ternarylogic_epi64(_mm512_add_epi16(mh, mh), xv, ph, 0xf1);
            mv = _mm512_and_si512(ph, xv);
        }
    }
    return _mm512_movepi16_mask(found);
}
static const CompareFn compare_with[CPU_LEVELS] = {compare_plain, compare_plain, compare_avx2, compare_avx512, compare_avx512};
#else
static const CompareFn compare_with[CPU_LEVELS] = {compare_plain, compare_plain, compare_plain, compare_plain, compare_plain};
#endif

uint32_t sections_compare(const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors, int n, int level) {
    return compare_with[level](match, text, m, errors, n);
}

double chance_of(int64_t letters, int64_t k) {
    /* fitted to the shares for 8 to 64 letters */
    double enough = .465 * (double)letters - .6, one = 1.08 + 61 / ((double)letters + 14);
    return (double)k < enough ? exp2(((double)k - enough) * one) : 1;
}

Section section_make(const Query *q, int64_t start, int64_t end, int errors, int64_t lo, int64_t hi, int64_t k) {
    static const double MOST = .2; /* else it says too little */
    Section s = {0};
    if (k > SECTIONS_MOST_ERRORS) return s;
    bool behind = hi - end >= start - lo;
    int64_t m = min64(behind ? hi - end : start - lo, SECTION_LETTERS), first = behind ? end : start - m;
    s.match = ((1ull << (SECTION_LETTERS - m)) - 1) * 0x0001000100010001ull; /* always matching keeps unused rows at 0 */
    int saying = 0;
    for (int64_t i = 0; i < m; i++) {
        uint8_t set = q->set[first + i];
        saying += !(set & (set - 1));
        for (int c = 0; c < 4; c++)
            if (set >> c & 1) s.match |= 1ull << (16 * c + SECTION_LETTERS - m + i);
    }
    if (saying <= k || chance_of(saying, k) > MOST) return (Section){0};
    /* Up to there the text may have shifted by the errors in the part, or by k. */
    s.from = (int32_t)(first - (behind ? errors : k));
    s.m = (uint8_t)m, s.errors = (uint8_t)k;
    return s;
}
