/* See byte_filter.h. */
#include "byte_filter.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

/* --- sharing out ---------------------------------------------------------- */
/* Which values each byte may have in a set of words. */
typedef struct {
    uint64_t has[3][4];
} Values;

enum { GROUPS = 8, MOST_CLUSTERS = 256 };

static void add_word(Values *v, const Seed *s) {
    for (int b = 0; b < 3; b++) {
        int known = s->letters - 4 * b; /* letters of the word in this byte */
        known = known < 0 ? 0 : known > 4 ? 4 : known;
        for (unsigned x = s->word >> 8 * b & ((1u << 2 * known) - 1); x < 256; x += 1u << 2 * known)
            v->has[b][x / 64] |= 1ull << (x % 64);
    }
}

/* The share of random positions that fit to one value for every byte. */
static double share(const Values *a, const Values *b) {
    double product = 1;
    for (int i = 0; i < 3; i++) {
        int n = 0;
        for (int w = 0; w < 4; w++) n += __builtin_popcountll(a->has[i][w] | b->has[i][w]);
        product *= n / 256.;
    }
    return product;
}

/* Words that fit well together: at the same place of the query, with the first
 * error in the same byte. Then the other bytes have few values. */
static int cluster(const Seed *s, const Query *q) {
    int i = 0;
    while (i < s->letters && s->at + i < q->m && q->set[s->at + i] >> (s->word >> 2 * i & 3) & 1) i++;
    return (int)((unsigned)s->at * 3 + (unsigned)(i < 12 ? i / 4 : 2)) % MOST_CLUSTERS;
}

typedef struct {
    double share;
    int cluster;
} Size;

static int larger_first(const void *a, const void *b) {
    const Size *x = a, *y = b;
    return (x->share < y->share) - (x->share > y->share);
}

double byte_filter_make(ByteFilter *f, const Seed *s, int64_t n, const Query *q) {
    static const Values none;
    Values *clusters = xcalloc(MOST_CLUSTERS, sizeof *clusters), group[GROUPS] = {0};
    double size[GROUPS] = {0}, all = 0;
    for (int64_t i = 0; i < n; i++) add_word(&clusters[cluster(&s[i], q)], &s[i]);
    Size order[MOST_CLUSTERS];
    for (int i = 0; i < MOST_CLUSTERS; i++) order[i] = (Size){share(&clusters[i], &none), i};
    qsort(order, MOST_CLUSTERS, sizeof *order, larger_first);
    memset(f, 0, sizeof *f);
    for (int i = 0; i < MOST_CLUSTERS && order[i].share > 0; i++) {
        /* into the group that grows least */
        const Values *c = &clusters[order[i].cluster];
        int best = 0;
        double least = 2;
        for (int g = 0; g < GROUPS; g++) {
            double more = share(c, &group[g]) - size[g];
            if (more < least) least = more, best = g;
        }
        size[best] += least;
        for (int b = 0; b < 3; b++)
            for (int w = 0; w < 4; w++) group[best].has[b][w] |= c->has[b][w];
    }
    for (int g = 0; g < GROUPS; g++) {
        all += size[g];
        for (int b = 0; b < 3; b++)
            for (int x = 0; x < 256; x++) f->groups[b][x] |= (uint8_t)((group[g].has[b][x / 64] >> (x % 64) & 1) << g);
    }
    xfree(clusters);
    return all;
}

/* --- looking -------------------------------------------------------------- */
static int64_t filter_plain(const ByteFilter *f, const uint8_t *packed, int64_t count, uint16_t *out) {
    int64_t n = 0;
    for (int64_t i = 0; i < count; i++) {
        out[n] = (uint16_t)i;
        n += (f->groups[0][packed[i]] & f->groups[1][packed[i + 1]] & f->groups[2][packed[i + 2]]) != 0;
    }
    return n;
}

#if defined(__x86_64__)
#include <immintrin.h>
#define VBMI __attribute__((target("avx512f,avx512bw,avx512vbmi,bmi")))

/* table[index] for 64 bytes at once: two halves of 128 values, chosen by the top bit */
VBMI static inline __m512i look(const __m512i *t, __m512i index) {
    return _mm512_mask_blend_epi8(_mm512_movepi8_mask(index), _mm512_permutex2var_epi8(t[0], index, t[1]),
                                  _mm512_permutex2var_epi8(t[2], index, t[3]));
}

VBMI static int64_t filter_vbmi(const ByteFilter *f, const uint8_t *packed, int64_t count, uint16_t *out) {
    const __m512i *t = (const __m512i *)(const void *)f->groups;
    int64_t n = 0;
    for (int64_t i = 0; i < count; i += 64) {
        __m512i a = look(t, _mm512_loadu_si512(packed + i)), b = look(t + 4, _mm512_loadu_si512(packed + i + 1));
        __m512i c = look(t + 8, _mm512_loadu_si512(packed + i + 2));
        uint64_t hit = _mm512_test_epi8_mask(_mm512_and_si512(a, b), c);
        for (; hit; hit &= hit - 1) out[n++] = (uint16_t)(i + __builtin_ctzll(hit));
    }
    return n;
}
#endif

bool byte_filter_fast(void) {
#if defined(__x86_64__)
    return cpu_level() >= 3 && __builtin_cpu_supports("avx512vbmi");
#else
    return false;
#endif
}

ByteFilterFn byte_filter(void) {
#if defined(__x86_64__)
    if (byte_filter_fast()) return filter_vbmi;
#endif
    return filter_plain;
}
