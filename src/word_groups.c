/* See word_groups.h. */
#include "word_groups.h"
#include "util.h"
#include <string.h>

#define ALWAYS_INLINE static inline __attribute__((always_inline))

ALWAYS_INLINE Values values_of(const Seed *s, Fields f) {
    Values v = {0};
    uint32_t count = 1u << 2 * f.letters;
    for (int i = 0; i < f.fields; i++) {
        int known = s->ref.letters - f.letters * i; /* letters of the word in this field */
        known = known < 0 ? 0 : known > f.letters ? f.letters : known;
        uint32_t next = 1u << 2 * known;
        for (uint32_t x = s->word >> 2 * f.letters * i & (next - 1); x < count; x += next) v.has[i] |= 1ull << x;
    }
    return v;
}

/* The share of random positions that fit to one value for every field. */
ALWAYS_INLINE double share(const Values *a, const Values *b, Fields f) {
    int64_t n = 1;
    for (int i = 0; i < f.fields; i++) n *= __builtin_popcountll(a->has[i] | b->has[i]);
    return (double)n / 16777216.;
}

/* Words that differ only in the last field pass together without letting
 * anything else pass. They were listed one after the other. */
ALWAYS_INLINE int64_t join_words(Values *v, const Seed *s, int64_t n, Fields f) {
    int64_t count = 0;
    int last = f.fields - 1;
    for (int64_t i = 0; i < n; i++) {
        Values now = values_of(&s[i], f);
        if (count && !memcmp(&v[count - 1], &now, (size_t)last * sizeof *now.has)) v[count - 1].has[last] |= now.has[last];
        else v[count++] = now;
    }
    return count;
}

#if defined(__x86_64__)
#include <immintrin.h>

/* share_out for 4 fields, 8 groups at a time; what they have stands next to
 * each other here, and sizes are counted instead of shares. */
__attribute__((target("avx512f,avx512dq,avx512vpopcntdq"))) static double share_out_avx512(const Values *v, int64_t n, Values *group,
                                                                                           int groups) {
    enum { FIELDS = 4 };
    uint64_t has[FIELDS][MOST_GROUPS] = {{0}};
    int64_t size[MOST_GROUPS] = {0}, all = 0;
    for (int64_t i = 0; i < n; i++) {
        __m512i least = _mm512_set1_epi64(INT64_MAX), best = _mm512_setzero_si512();
        __m512i number = _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7);
        for (int g = 0; g < groups; g += 8, number = _mm512_add_epi64(number, _mm512_set1_epi64(8))) {
            __m512i product = _mm512_set1_epi64(1);
            for (int b = 0; b < FIELDS; b++) {
                __m512i both = _mm512_or_si512(_mm512_loadu_si512(&has[b][g]), _mm512_set1_epi64((int64_t)v[i].has[b]));
                product = _mm512_mul_epu32(product, _mm512_popcnt_epi64(both)); /* at most 64^4 */
            }
            __m512i more = _mm512_sub_epi64(product, _mm512_loadu_si512(&size[g]));
            __mmask8 less = _mm512_cmplt_epi64_mask(more, least);
            least = _mm512_mask_mov_epi64(least, less, more);
            best = _mm512_mask_mov_epi64(best, less, number);
        }
        int64_t grows = _mm512_reduce_min_epi64(least);
        int64_t into = _mm512_mask_reduce_min_epi64(_mm512_cmpeq_epi64_mask(least, _mm512_set1_epi64(grows)), best);
        /* written as whole vectors: reading those back right after writing only a part would take long */
        __mmask8 lane = (__mmask8)(1u << into % 8);
        into = into / 8 * 8;
        __m512i sizes = _mm512_loadu_si512(&size[into]);
        _mm512_storeu_si512(&size[into], _mm512_mask_add_epi64(sizes, lane, sizes, _mm512_set1_epi64(grows)));
        for (int b = 0; b < FIELDS; b++) {
            __m512i old = _mm512_loadu_si512(&has[b][into]);
            _mm512_storeu_si512(&has[b][into], _mm512_mask_or_epi64(old, lane, old, _mm512_set1_epi64((int64_t)v[i].has[b])));
        }
    }
    memset(group, 0, (size_t)groups * sizeof *group);
    for (int g = 0; g < groups; g++) {
        all += size[g];
        for (int b = 0; b < FIELDS; b++) group[g].has[b] = has[b][g];
    }
    double share = (double)all / 16777216.;
    return share < 1 ? share : 1;
}
#endif

/* Each word goes into the group that grows least. */
ALWAYS_INLINE double share_out(const Values *v, int64_t n, Values *group, int groups, Fields f) {
    double size[MOST_GROUPS] = {0}, all = 0;
    memset(group, 0, (size_t)groups * sizeof *group);
    for (int64_t i = 0; i < n; i++) {
        int best = 0;
        double least = 2;
        for (int g = 0; g < groups && least > 0; g++) {
            double more = share(&v[i], &group[g], f) - size[g];
            if (more < least) least = more, best = g;
        }
        size[best] += least;
        for (int b = 0; b < f.fields; b++) group[best].has[b] |= v[i].has[b];
    }
    for (int g = 0; g < groups; g++) all += size[g];
    return all < 1 ? all : 1;
}

ALWAYS_INLINE int choose_rounds(Values *best, const Seed *s, int64_t n, Fields f, LookCosts c, double *passes) {
    /* nanoseconds for comparing a word with a group */
    const bool fast = f.fields == 4 && cpu_level() >= 4;
    const double PER_SHARE = fast ? .7 : 6;
    Values *v = xmalloc((size_t)n * sizeof *v), group[MOST_GROUPS];
    double time = 0;
    int chosen = 0;
    n = join_words(v, s, n, f);
    for (int rounds = 1; rounds <= MOST_ROUNDS; rounds *= 2) {
        double sharing = PER_SHARE * (double)n * GROUPS_PER_ROUND * rounds;
        if (chosen && (time - rounds * c.round) * c.positions < sharing) break;
        double p;
#if defined(__x86_64__)
        if (fast) p = share_out_avx512(v, n, group, GROUPS_PER_ROUND * rounds);
        else
#endif
            p = share_out(v, n, group, GROUPS_PER_ROUND * rounds, f);
        double t = rounds * c.round + p * c.passed;
        if (chosen && t >= time) continue;
        time = t, *passes = p, chosen = rounds;
        memcpy(best, group, sizeof *group * GROUPS_PER_ROUND * (size_t)rounds);
    }
    xfree(v);
    return chosen;
}

int words_share_out(Values group[MOST_GROUPS], const Seed *s, int64_t n, Fields f, LookCosts c, double *passes) {
    /* with the number of fields known, the compiler makes much faster loops */
    if (f.fields == 4) return choose_rounds(group, s, n, (Fields){4, 3}, c, passes);
    return choose_rounds(group, s, n, (Fields){6, 2}, c, passes);
}
