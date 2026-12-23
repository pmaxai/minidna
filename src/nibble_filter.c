/* See nibble_filter.h. */
#include "nibble_filter.h"
#include "util.h"
#include <math.h>
#include <string.h>

enum { NIBBLES = 6, MOST_GROUPS = 8 * NIBBLE_MOST_ROUNDS };

/* --- sharing out ---------------------------------------------------------- */
/* Which values each nibble may have in a set of words. */
typedef struct {
    uint16_t has[NIBBLES];
} Values;

static Values values_of(const Seed *s) {
    Values v;
    for (int i = 0; i < NIBBLES; i++) {
        int known = s->letters - 2 * i; /* letters of the word in this nibble */
        if (known >= 2) v.has[i] = (uint16_t)(1u << (s->word >> 4 * i & 15));
        else v.has[i] = known == 1 ? (uint16_t)(0x1111u << (s->word >> 4 * i & 3)) : 0xffff;
    }
    return v;
}

/* The share of random positions that fit to one value for every nibble. */
static double share(const Values *a, const Values *b) {
    int n = 1;
    for (int i = 0; i < NIBBLES; i++) n *= __builtin_popcount((unsigned)a->has[i] | b->has[i]);
    return n / 16777216.;
}

/* Words that differ only in the last nibble pass together without letting
 * anything else pass. They were listed one after the other. */
static int64_t join_words(Values *v, const Seed *s, int64_t n) {
    int64_t count = 0;
    for (int64_t i = 0; i < n; i++) {
        Values now = values_of(&s[i]);
        if (count && !memcmp(&v[count - 1], &now, (NIBBLES - 1) * sizeof *now.has)) v[count - 1].has[NIBBLES - 1] |= now.has[NIBBLES - 1];
        else v[count++] = now;
    }
    return count;
}

/* Each word goes into the group that grows least. */
static double share_out(const Values *v, int64_t n, Values *group, int groups) {
    double size[MOST_GROUPS] = {0}, all = 0;
    memset(group, 0, (size_t)groups * sizeof *group);
    for (int64_t i = 0; i < n; i++) {
        int best = 0;
        double least = 2;
        for (int g = 0; g < groups && least > 0; g++) {
            double more = share(&v[i], &group[g]) - size[g];
            if (more < least) least = more, best = g;
        }
        size[best] += least;
        for (int b = 0; b < NIBBLES; b++) group[best].has[b] |= v[i].has[b];
    }
    for (int g = 0; g < groups; g++) all += size[g];
    return all < 1 ? all : 1;
}

double nibble_filter_make(NibbleFilter *f, const Seed *s, int64_t n, int cpu_level) {
    NibbleCosts costs = nibble_filter_costs(cpu_level);
    Values *v = xmalloc((size_t)n * sizeof *v), group[MOST_GROUPS], best[MOST_GROUPS];
    double time = 0, passes = 1;
    n = join_words(v, s, n);
    f->rounds = 0;
    for (int rounds = 1; rounds <= NIBBLE_MOST_ROUNDS; rounds *= 2) {
        if (f->rounds && rounds * costs.round > time) break;
        double p = share_out(v, n, group, 8 * rounds), t = rounds * costs.round + p * costs.passed;
        if (f->rounds && t >= time) continue;
        time = t, passes = p;
        f->rounds = rounds;
        memcpy(best, group, sizeof *group * 8 * (size_t)rounds);
    }
    xfree(v);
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
    static const NibbleCosts costs[4] = {{.85, .001, 3}, {.02, .08, 3}, {0, .042, 3}, {0, .032, 3}};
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

/* Writes the numbers of the bits set in `hit`. Nearly always there are few, so
 * the first ones are written without looking how many there are: guessing that
 * wrongly would cost more than all the rest. */
#define WRITE_FOUND(few, count_trailing_zeros)                                                                         \
    int found_now = _mm_popcnt_u64(hit);                                                                               \
    for (int j = 0; j < few; j++, hit &= hit - 1) out[n + j] = (uint16_t)(i + (int64_t)count_trailing_zeros(hit));     \
    if (__builtin_expect(found_now > few, 0))                                                                          \
        for (int j = few; hit; j++, hit &= hit - 1) out[n + j] = (uint16_t)(i + (int64_t)count_trailing_zeros(hit));   \
    n += found_now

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
        if (!hit) continue;
        WRITE_FOUND(1, __builtin_ctz);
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
        if (!hit) continue;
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
        if (!hit) continue;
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
