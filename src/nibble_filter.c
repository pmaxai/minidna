/* See nibble_filter.h. */
#include "nibble_filter.h"
#include "found.h"
#include "util.h"
#include <math.h>
#include <string.h>

enum { NIBBLES = 6 };

double nibble_filter_make(NibbleFilter *f, const Seed *s, int64_t n, int cpu_level, int64_t positions) {
    NibbleCosts costs = nibble_filter_costs(cpu_level);
    Values best[MOST_GROUPS];
    double passes;
    f->rounds = words_share_out(best, s, n, (Fields){NIBBLES, 2}, (LookCosts){(double)positions, costs.round, costs.passed}, &passes);
    memset(f->half, 0, sizeof f->half);
    for (int g = 0; g < 8 * f->rounds; g++)
        for (int b = 0; b < NIBBLES; b++)
            for (int x = 0; x < 16; x++) f->half[g / 8][b][x] |= (uint8_t)((best[g].has[b] >> x & 1) << g % 8);
    if (cpu_level) return passes;
    memset(f->whole, 0, sizeof f->whole);
    for (int r = 0; r < f->rounds; r++)
        for (int b = 0; b < 3; b++)
            for (int x = 0; x < 256; x++) f->whole[b][x] |= (uint64_t)(f->half[r][2 * b][x & 15] & f->half[r][2 * b + 1][x >> 4]) << 8 * r;
    return passes;
}

double nibble_filter_guess(double words, double chance, int parts, bool exact, int rounds) {
    if (exact) { /* sharing out well makes the groups about 0.7 times as varied as by chance */
        double groups = 8 * rounds, values = 1 - pow(15 / 16., fmax(1, .7 * words / groups)), all = groups * pow(values, NIBBLES);
        return all < 1 ? all : 1;
    }
    /* found by comparing with the real shares for 25 kinds of query, mostly right within a factor of 2 */
    double mixed = 3.6e-6 * words * sqrt(words * chance) * (parts > 2 ? 1.2 * parts : 1);
    double p = chance + mixed + fmin(words, 3000) / 120000;
    p *= rounds >= 8 ? 1 : rounds >= 4 ? 3.3 : rounds >= 2 ? 10 : 30;
    return p < 1 ? p : 1;
}

/* --- looking -------------------------------------------------------------- */
NibbleCosts nibble_filter_costs(int cpu_level) {
    /* plain C looks at all rounds at once */
    static const NibbleCosts costs[CPU_LEVELS] = {{.85, .001, 3}, {.02, .08, 3}, {0, .05, 3}, {0, .032, 3}, {0, .032, 3}};
    return costs[cpu_level];
}

static int64_t filter_plain(const NibbleFilter *f, const uint8_t *packed, int64_t count, uint16_t *out) {
    int64_t n = 0;
    for (int64_t i = 0; i < count; i++) {
        out[n] = (uint16_t)i;
        n += (f->whole[0][packed[i]] & f->whole[1][packed[i + 1]] & f->whole[2][packed[i + 2]]) != 0;
    }
    return n;
}

#if defined(__x86_64__)
#include <immintrin.h>

/* The number of the lowest bit that is set; anything if there is none. */
static inline int first_of_16(uint32_t hit) { return __builtin_ctz(hit | 1u << 16); }

__attribute__((target("ssse3,popcnt"))) static int64_t filter_sse(const NibbleFilter *f, const uint8_t *packed, int64_t count,
                                                                  uint16_t *out) {
    const __m128i low = _mm_set1_epi8(15);
    int64_t n = 0;
#define LOOK(r, b) _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)(const void *)f->half[r][b]), x##b)
#define NIBBLE_PAIR(a, b, at)                                                                                          \
    __m128i x##a = _mm_loadu_si128((const __m128i *)(const void *)(packed + i + at));                                  \
    __m128i x##b = _mm_and_si128(_mm_srli_epi16(x##a, 4), low);                                                        \
    x##a = _mm_and_si128(x##a, low)
    for (int64_t i = 0; i < count; i += 16) {
        fetch_ahead(packed + i, 16);
        NIBBLE_PAIR(0, 1, 0);
        NIBBLE_PAIR(2, 3, 1);
        NIBBLE_PAIR(4, 5, 2);
        __m128i found = _mm_setzero_si128();
        for (int r = 0; r < f->rounds; r++) {
            __m128i a = _mm_and_si128(_mm_and_si128(LOOK(r, 0), LOOK(r, 1)), LOOK(r, 2));
            __m128i b = _mm_and_si128(_mm_and_si128(LOOK(r, 3), LOOK(r, 4)), LOOK(r, 5));
            found = _mm_or_si128(found, _mm_and_si128(a, b));
        }
        uint32_t hit = 0xffff & ~(uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(found, _mm_setzero_si128()));
        WRITE_FOUND(1, first_of_16);
    }
#undef LOOK
#undef NIBBLE_PAIR
    return n;
}

__attribute__((target("avx2,bmi,popcnt"))) static int64_t filter_avx2(const NibbleFilter *f, const uint8_t *packed, int64_t count,
                                                                      uint16_t *out) {
    const __m256i low = _mm256_set1_epi8(15);
    int64_t n = 0;
#define LOOK(r, b)                                                                                                     \
    _mm256_shuffle_epi8(_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i *)(const void *)f->half[r][b])), x##b)
#define NIBBLE_PAIR(a, b, at)                                                                                          \
    __m256i x##a = _mm256_loadu_si256((const __m256i *)(const void *)(packed + i + at));                               \
    __m256i x##b = _mm256_and_si256(_mm256_srli_epi16(x##a, 4), low);                                                  \
    x##a = _mm256_and_si256(x##a, low)
    for (int64_t i = 0; i < count; i += 32) {
        fetch_ahead(packed + i, 32);
        NIBBLE_PAIR(0, 1, 0);
        NIBBLE_PAIR(2, 3, 1);
        NIBBLE_PAIR(4, 5, 2);
        __m256i found = _mm256_setzero_si256();
        for (int r = 0; r < f->rounds; r++) {
            __m256i a = _mm256_and_si256(_mm256_and_si256(LOOK(r, 0), LOOK(r, 1)), LOOK(r, 2));
            __m256i b = _mm256_and_si256(_mm256_and_si256(LOOK(r, 3), LOOK(r, 4)), LOOK(r, 5));
            found = _mm256_or_si256(found, _mm256_and_si256(a, b));
        }
        uint64_t hit = ~(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(found, _mm256_setzero_si256()));
        WRITE_FOUND(2, _tzcnt_u64);
    }
#undef LOOK
#undef NIBBLE_PAIR
    return n;
}

__attribute__((target("avx512f,avx512bw,bmi,popcnt"))) static int64_t filter_avx512(const NibbleFilter *f, const uint8_t *packed,
                                                                                    int64_t count, uint16_t *out) {
    const __m512i low = _mm512_set1_epi8(15);
    int64_t n = 0;
#define LOOK(r, b)                                                                                                     \
    _mm512_shuffle_epi8(_mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i *)(const void *)f->half[r][b])), x##b)
#define NIBBLE_PAIR(a, b, at)                                                                                          \
    __m512i x##a = _mm512_loadu_si512(packed + i + at), x##b = _mm512_and_si512(_mm512_srli_epi16(x##a, 4), low);      \
    x##a = _mm512_and_si512(x##a, low)
    for (int64_t i = 0; i < count; i += 64) {
        fetch_ahead(packed + i, 64);
        NIBBLE_PAIR(0, 1, 0);
        NIBBLE_PAIR(2, 3, 1);
        NIBBLE_PAIR(4, 5, 2);
        __m512i found = _mm512_setzero_si512();
        for (int r = 0; r < f->rounds; r++) {
            __m512i a = _mm512_ternarylogic_epi64(LOOK(r, 0), LOOK(r, 1), LOOK(r, 2), 0x80); /* and */
            __m512i b = _mm512_ternarylogic_epi64(LOOK(r, 3), LOOK(r, 4), LOOK(r, 5), 0x80);
            found = _mm512_ternarylogic_epi64(found, a, b, 0xf8); /* found | (a & b) */
        }
        uint64_t hit = _mm512_test_epi8_mask(found, found);
        WRITE_FOUND(4, _tzcnt_u64);
    }
    return n;
}
#endif

NibbleFilterFn nibble_filter(int cpu_level) {
#if defined(__x86_64__)
    if (cpu_level >= 3) return filter_avx512;
    if (cpu_level >= 2) return filter_avx2;
    if (cpu_level >= 1) return filter_sse;
#endif
    (void)cpu_level;
    return filter_plain;
}
