/* See starts.h. The distance table of Sellers (J. Algorithms 1980), only the
 * diagonals that a hit with so few errors can touch. Every cell holds cost and
 * start together in one number, cost * one + (width - 1 - diagonal of the
 * start), so the smaller number is the smaller cost and then the later start,
 * and taking the minimum keeps the right start on its own. */
#include "starts.h"
#include "util.h"
#include <string.h>

enum {
    MOST_WIDTH = 256, /* diagonals */
    MOST_LANES = 32,
    WILD = 31, /* fits every letter, and also NOTHING */
    NOTHING = 16, /* like N */
};

typedef struct {
    int64_t m, width; /* a power of 2 times the lanes */
    int64_t first, n; /* the diagonals of the ends */
    int16_t one, limit; /* limit: more errors than any hit has */
    const int16_t *pattern; /* backwards, WILD behind it, both sides padded */
    const int16_t *text;    /* bits of the letters; [0] is right of column 0 of diagonal 0 */
    int16_t (*out)[MOST_LANES]; /* per end: the vector that holds it */
} Band;

typedef void (*BandFn)(const Band *b);

#if defined(__x86_64__)
#include <immintrin.h>

#define TARGET __attribute__((target("ssse3")))
#define VEC __m128i
#define LANES 8
#define NAME(x) x##_sse
#define LOAD(p) _mm_loadu_si128((const __m128i *)(const void *)(p))
#define STORE(p, v) _mm_storeu_si128((__m128i *)(void *)(p), v)
#define ALL(x) _mm_set1_epi16(x)
#define ADD(a, b) _mm_add_epi16(a, b)
#define MIN(a, b) _mm_min_epi16(a, b)
#define NONE(a, b, x) _mm_and_si128(_mm_cmpeq_epi16(_mm_and_si128(a, b), _mm_setzero_si128()), x)
#define UP(before, v) _mm_alignr_epi8(v, before, 14)
#define DOWN(v, behind) _mm_alignr_epi8(behind, v, 2)
#include "starts_template.h"
#undef TARGET
#undef VEC
#undef LANES
#undef NAME
#undef LOAD
#undef STORE
#undef ALL
#undef ADD
#undef MIN
#undef NONE
#undef UP
#undef DOWN

#define TARGET __attribute__((target("avx2")))
#define VEC __m256i
#define LANES 16
#define NAME(x) x##_avx2
#define LOAD(p) _mm256_loadu_si256((const __m256i *)(const void *)(p))
#define STORE(p, v) _mm256_storeu_si256((__m256i *)(void *)(p), v)
#define ALL(x) _mm256_set1_epi16(x)
#define ADD(a, b) _mm256_add_epi16(a, b)
#define MIN(a, b) _mm256_min_epi16(a, b)
#define NONE(a, b, x) _mm256_and_si256(_mm256_cmpeq_epi16(_mm256_and_si256(a, b), _mm256_setzero_si256()), x)
#define UP(before, v) _mm256_alignr_epi8(v, _mm256_permute2x128_si256(before, v, 0x21), 14)
#define DOWN(v, behind) _mm256_alignr_epi8(_mm256_permute2x128_si256(v, behind, 0x21), v, 2)
#include "starts_template.h"
#undef TARGET
#undef VEC
#undef LANES
#undef NAME
#undef LOAD
#undef STORE
#undef ALL
#undef ADD
#undef MIN
#undef NONE
#undef UP
#undef DOWN

#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl")))
#define VEC __m512i
#define LANES 32
#define NAME(x) x##_avx512
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p, v) _mm512_storeu_si512(p, v)
#define ALL(x) _mm512_set1_epi16(x)
#define ADD(a, b) _mm512_add_epi16(a, b)
#define MIN(a, b) _mm512_min_epi16(a, b)
#define NONE(a, b, x) _mm512_maskz_mov_epi16(_mm512_testn_epi16_mask(a, b), x)
#define UP(before, v) _mm512_alignr_epi8(v, _mm512_alignr_epi64(v, before, 6), 14)
#define DOWN(v, behind) _mm512_alignr_epi8(_mm512_alignr_epi64(behind, v, 2), v, 2)
#include "starts_template.h"

/* The bits of n letters, and up to 15 more. */
__attribute__((target("ssse3"))) static void letter_bits(const uint8_t *code, int64_t n, int16_t *bits) {
    const __m128i bit = _mm_setr_epi8(1, 2, 4, 8, NOTHING, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    for (int64_t i = 0; i < n; i += 16) {
        __m128i b = _mm_shuffle_epi8(bit, _mm_loadu_si128((const __m128i *)(const void *)(code + i)));
        _mm_storeu_si128((__m128i *)(void *)(bits + i), _mm_unpacklo_epi8(b, _mm_setzero_si128()));
        _mm_storeu_si128((__m128i *)(void *)(bits + i + 8), _mm_unpackhi_epi8(b, _mm_setzero_si128()));
    }
}

/* The narrowest vectors that hold the whole band, else the widest there are. */
static BandFn choose_band(int level, int64_t need, int64_t *width, int *lanes) {
    int64_t unit = level < 2 || need <= 16 ? 16 : level < 3 || need <= 32 ? 32 : 64;
    *lanes = (int)unit / 2;
    *width = (need + unit - 1) / unit * unit;
    return unit == 16 ? run_sse : unit == 32 ? run_avx2 : run_avx512;
}
#else
static void letter_bits(const uint8_t *code, int64_t n, int16_t *bits) { (void)code, (void)n, (void)bits; }
static BandFn choose_band(int level, int64_t need, int64_t *width, int *lanes) { return (void)level, *width = need, *lanes = 1, NULL; }
#endif

static void prepare(Starts *s, const Query *q) {
    if (s->q == q) return;
    enum { PAD = MOST_WIDTH / 2 + MOST_LANES };
    s->q = q;
    s->pattern = grow(s->pattern, &s->pattern_cap, q->m + 2 * PAD, sizeof *s->pattern);
    int16_t *p = s->pattern + PAD;
    memset(s->pattern, 0, PAD * sizeof *p);
    for (int64_t i = 0; i < q->m; i++) p[i] = q->set[q->m - 1 - i];
    for (int64_t i = 0; i < PAD; i++) p[q->m + i] = WILD;
}

/* Up to n ends together; how many, or 0 if this is not the way for them. */
static int64_t find_some(Starts *s, const Query *q, const uint8_t *text, int64_t first, int64_t n, const int32_t *cost, int32_t *len,
                         int64_t stride) {
    int64_t k = 0;
    n = min64(n, MOST_WIDTH);
    for (int64_t i = 0; i < n; i++) k = max64(k, cost[i]);
    n = min64(n, min64(max64(64 - 2 * k, 4 * k), MOST_WIDTH - 2 * k)); /* a long run in pieces that use the band well */
    if (n * q->words < 3) return 0;
    Band b = {.m = q->m, .first = k, .n = n};
    int lanes;
    BandFn run = choose_band(s->level, n + 2 * k, &b.width, &lanes);
    int bits = 64 - __builtin_clzll((uint64_t)b.width - 1);
    if ((k + 3) << bits > INT16_MAX) return 0;
    b.one = (int16_t)(1 << bits);
    b.limit = (int16_t)((k + 1) << bits | (b.one - 1));
    prepare(s, q);
    b.pattern = s->pattern + MOST_WIDTH / 2 + MOST_LANES;
    /* diagonal 0 starts at this letter, which may lie before the text; the band never reads more than `letters` */
    int64_t from = first + 1 - q->m - k, letters = q->m + b.width + 1, before = max64(-from, 0);
    int64_t there = min64(first + n - max64(from, 0), letters - before);
    s->text = grow(s->text, &s->text_cap, letters + 2 * STARTS_PAD, sizeof *s->text);
    for (int64_t i = 0; i < before; i++) s->text[i] = NOTHING;
    letter_bits(text + max64(from, 0), there, s->text + before);
    for (int64_t i = before + there; i < letters; i++) s->text[i] = NOTHING;
    b.text = s->text;
    int16_t out[MOST_WIDTH][MOST_LANES];
    b.out = out;
    run(&b);
    for (int64_t i = 0; i < n; i++) {
        int64_t d = k + i, start = b.width - 1 - (out[i][d / 2 % lanes] & (b.one - 1));
        len[i * stride] = (int32_t)(q->m + d - start);
    }
    return n;
}

void starts_find(Starts *s, const Query *q, const uint8_t *text, int64_t first, int64_t n, const int32_t *cost, int32_t *len,
                 int64_t stride) {
    for (int64_t i = 0; i < n;) {
        int64_t done = s->level ? find_some(s, q, text, first + i, n - i, cost + i, len + i * stride, stride) : 0;
        if (!done) len[i * stride] = (int32_t)query_length(q, text, first + i + 1, cost[i]), done = 1;
        i += done;
    }
}

void starts_init(Starts *s) { *s = (Starts){.level = cpu_level()}; }

void starts_free(Starts *s) {
    xfree(s->pattern);
    xfree(s->text);
    *s = (Starts){0};
}
