/* See triple_filter.h. */
#include "triple_filter.h"
#include "util.h"
#include <math.h>
#include <string.h>

const double TRIPLE_FIXED = .04, TRIPLE_ROUND = .022, TRIPLE_PASSED = 1.2;

double triple_filter_make(TripleFilter *f, const Seed *s, int64_t n, int64_t positions) {
    Values group[MOST_GROUPS];
    double passes;
    f->rounds = words_share_out(group, s, n, (Fields){TRIPLES, 3}, (LookCosts){(double)positions, TRIPLE_ROUND, TRIPLE_PASSED}, &passes);
    memset(f->table, 0, sizeof f->table);
    for (int g = 0; g < 8 * f->rounds; g++)
        for (int i = 0; i < TRIPLES; i++)
            for (int x = 0; x < 64; x++) f->table[g / 8][i][x] |= (uint8_t)((group[g].has[i] >> x & 1) << g % 8);
    return passes;
}

double triple_filter_guess(double words, double chance, int64_t parts, bool exact, int rounds) {
    /* fitted to the real shares for 213 sets of words of 1 to 19 queries, mostly right within a factor of 1.6 */
    static const double exacts[4][2] = {{-17.3, 2.58}, {-19.1, 2.62}, {-20.7, 2.62}, {-23.4, 2.81}};
    static const double errors[4][4] = {{-6.17, .81, 1.15, .47}, {-7.81, .93, 1.15, .52}, {-10., 1.12, 1.12, .57}, {-11.9, 1.24, 1., .59}};
    int r = rounds >= 8 ? 3 : rounds / 2;
    const double *e = errors[r];
    double p = chance + (exact ? exp(exacts[r][0] + exacts[r][1] * log(words))
                               : exp(e[0] + e[1] * log(words) + e[2] * log((double)parts) + e[3] * log(chance)));
    return p < 1 ? p : 1;
}

#if defined(__x86_64__)
#include <immintrin.h>

#define VBMI2 __attribute__((target("avx512f,avx512bw,avx512vbmi,avx512vbmi2,popcnt")))

/* Writes the numbers of the bits set in `hit`, plus i. Whether there are any
 * can't be predicted, so 32 are written without looking. */
VBMI2 static inline int64_t write_found(uint64_t hit, int64_t i, uint16_t *out) {
    static const _Alignas(64) uint8_t count[64] = {
        0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31,
        32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63};
    __m512i base = _mm512_set1_epi16((short)i), at = _mm512_maskz_compress_epi8(hit, _mm512_load_si512(count));
    int64_t n = _mm_popcnt_u64(hit);
    _mm512_storeu_si512(out, _mm512_add_epi16(base, _mm512_cvtepu8_epi16(_mm512_castsi512_si256(at))));
    if (__builtin_expect(n > 32, 0))
        _mm512_storeu_si512(out + 32, _mm512_add_epi16(base, _mm512_cvtepu8_epi16(_mm512_extracti64x4_epi64(at, 1))));
    return n;
}

VBMI2 static int64_t look_vbmi(const TripleFilter *f, const uint8_t *packed, int64_t count, uint16_t *out) {
    const __m512i low2 = _mm512_set1_epi8(3), low4 = _mm512_set1_epi8(15);
    int64_t n = 0;
#define LOOK(r, i) _mm512_permutexvar_epi8(x##i, _mm512_load_si512(f->table[r][i]))
    for (int64_t i = 0; i < count; i += 64) {
        fetch_ahead(packed + i, 64);
        /* x0 to x3: letters 0-2, 3-5, 6-8 and 9-11 behind each byte in the low
         * 6 bits; the two above don't matter to the look-up. 0xca: a ? b : c */
        __m512i x0 = _mm512_loadu_si512(packed + i), b = _mm512_loadu_si512(packed + i + 1), c = _mm512_loadu_si512(packed + i + 2);
        __m512i x1 = _mm512_ternarylogic_epi64(low2, _mm512_srli_epi16(x0, 6), _mm512_slli_epi16(b, 2), 0xca);
        __m512i x2 = _mm512_ternarylogic_epi64(low4, _mm512_srli_epi16(b, 4), _mm512_slli_epi16(c, 4), 0xca);
        __m512i x3 = _mm512_srli_epi16(c, 2);
        __m512i found = _mm512_setzero_si512();
        for (int r = 0; r < f->rounds; r++) {
            __m512i first = _mm512_ternarylogic_epi64(LOOK(r, 0), LOOK(r, 1), LOOK(r, 2), 0x80); /* and */
            found = _mm512_ternarylogic_epi64(found, first, LOOK(r, 3), 0xf8);                   /* found | (first & last) */
        }
        n += write_found(_mm512_test_epi8_mask(found, found), i, out + n);
    }
#undef LOOK
    return n;
}
#endif

/* The same letter for letter, for tests on other processors. */
static int64_t look_plain(const TripleFilter *f, const uint8_t *packed, int64_t count, uint16_t *out) {
    int64_t n = 0;
    for (int64_t i = 0; i < count; i++) {
        uint32_t word = packed[i] | (uint32_t)packed[i + 1] << 8 | (uint32_t)packed[i + 2] << 16;
        uint8_t found = 0;
        for (int r = 0; r < f->rounds; r++) {
            uint8_t all = 0xff;
            for (int t = 0; t < TRIPLES; t++) all &= f->table[r][t][word >> 6 * t & 63];
            found |= all;
        }
        out[n] = (uint16_t)i;
        n += found != 0;
    }
    return n;
}

TripleFilterFn triple_filter(int cpu_level) {
#if defined(__x86_64__)
    if (cpu_level >= 4) return look_vbmi;
#endif
    (void)cpu_level;
    return look_plain;
}
