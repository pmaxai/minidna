/* See sections.h. Myers' algorithm (JACM 1999) in 32 lanes of 16 bits, as in
 * rows_template.h. */
#include "sections.h"
#include "columns.h"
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

/* The same in two vectors of 32 bytes, which take their steps in turns: gcc
 * makes slow code of longer ones, and one alone would mostly wait. */
#include <immintrin.h>
typedef uint16_t Half __attribute__((vector_size(32)));
typedef struct {
    Half a, for_one, for_two, for_both, pv, mv, cost, found;
    __m256i letters[4];
} HalfSet;
#define AVX2 __attribute__((target("avx2,bmi2")))
AVX2 ALWAYS_INLINE void half_begin(HalfSet *x, const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors) {
    const Half zero = {0};
    __m256i mask[4];
    Half count, most;
    columns_avx2(match, mask), columns_avx2(text, x->letters);
    memcpy(&count, m, sizeof count), memcpy(&most, errors, sizeof most);
    x->a = (Half)mask[0];
    x->for_one = x->a ^ (Half)mask[1], x->for_two = x->a ^ (Half)mask[2], x->for_both = x->for_one ^ (Half)mask[2] ^ (Half)mask[3];
    /* the upper m bits: AVX2 can't shift 16-bit numbers by different amounts, so both bytes come from tables by m - 1 */
    const __m256i high = _mm256_broadcastsi128_si256(_mm_setr_epi8(-128, -64, -32, -16, -8, -4, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1));
    const __m256i low = _mm256_broadcastsi128_si256(_mm_setr_epi8(0, 0, 0, 0, 0, 0, 0, 0, -128, -64, -32, -16, -8, -4, -2, -1));
    __m256i row = (__m256i)(count - 1);
    x->pv = (Half)_mm256_shuffle_epi8(high, row) << 8 | ((Half)_mm256_shuffle_epi8(low, row) & 255);
    x->mv = x->found = zero;
    x->cost = count - most - 1; /* top bit: found */
}

AVX2 ALWAYS_INLINE void half_step(HalfSet *x, Half *text) {
    Half pv = x->pv, mv = x->mv, one = -(*text & 1), two = -(*text >> 1 & 1);
    Half e = x->a ^ (x->for_one & one) ^ (x->for_two & two) ^ (x->for_both & one & two), xv = e | mv;
    Half xh = (((e & pv) + pv) ^ pv) | e;
    Half ph = mv | ~(xh | pv), mh = pv & xh;
    x->cost += (ph >> 15) - (mh >> 15);
    x->found |= x->cost;
    ph += ph;
    x->pv = (mh + mh) | ~(xv | ph);
    x->mv = ph & xv;
    *text >>= 2;
}

AVX2 static uint32_t compare_avx2(const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors, int n) {
    HalfSet p, q;
    half_begin(&p, match, text, m, errors);
    half_begin(&q, match + 16, text + 16, m + 16, errors + 16);
    for (int from = 0; from < n; from += 8) {
        Half now = (Half)p.letters[from / 8], other = (Half)q.letters[from / 8];
        for (int j = from; j < n && j < from + 8; j++) half_step(&p, &now), half_step(&q, &other);
    }
    /* the pack puts the middle quarters in the wrong order */
    return (uint32_t)_mm256_movemask_epi8(_mm256_permute4x64_epi64(_mm256_packs_epi16((__m256i)p.found, (__m256i)q.found), 0xd8));
}

/* The same with fewer steps, masks picked by mask registers as in rows.c. No
 * arrays with an alignment here: see word_filter.c. */
#include <immintrin.h>
#define AVX512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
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
    /* Straight from the masks of the query: there may be hundreds of thousands of sections, and a loop over the
     * letters can't guess any of them. */
    uint64_t once = 0, twice = 0;
    for (int c = 0; m && c < 4; c++) {
        const uint64_t *eq = q->eq + c * q->words + first / 64;
        const int shift = (int)(first % 64);
        uint64_t letters = (eq[0] >> shift | (shift + m > 64 ? eq[1] << (64 - shift) : 0)) & ((1ull << m) - 1);
        twice |= once & letters, once |= letters;
        s.match |= letters << (16 * c + SECTION_LETTERS - m);
    }
    const int saying = (int)m - __builtin_popcountll(twice);
    if (saying <= k - errors || chance_of(saying, k - errors) > MOST) return (Section){0}; /* for words with all errors */
    /* Up to there the text may have shifted by the errors in the part, or by k. */
    s.from = (int32_t)(first - (behind ? errors : k));
    s.m = (uint8_t)m, s.errors = (uint8_t)k;
    return s;
}
