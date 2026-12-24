/* See cells.h. */
#include "cells.h"
#include "util.h"
#include <string.h>

enum { ONE = 1 << CELLS_START_BITS, START = ONE - 1, NEVER = INT16_MAX };
/* A start is below CELLS_BAND. Costs that don't fit stay at NEVER, which is no hit, because k is below CELLS_BAND / 2. */
_Static_assert((int)CELLS_BAND <= (int)ONE && CELLS_BAND / 2 * ONE < NEVER, "start and cost fit into a number");

/* Exact letters can neither be changed nor left out, and nothing may stand between them. */
static void make_prices(Cells *c, const CellTask *t, int lanes, int64_t m) {
    const Query *of[2] = {NULL, NULL};
    for (int i = 0; i < lanes; i++)
        if (t[i].q) of[t[i].q->strand] = t[i].q;
    c->exact = (of[0] && query_has_exact(of[0])) || (of[1] && query_has_exact(of[1]));
    if (!c->exact) return;
    int16_t start[CELLS_LANES], end[CELLS_LANES];
    for (int i = 0; i < lanes; i++) {
        const Query *q = t[i].q;
        start[i] = (int16_t)(q ? q->exact_start : 0), end[i] = (int16_t)(q ? m - q->exact_end : m);
    }
    for (int16_t row = 0; row < m; row++)
        for (int i = 0; i < lanes; i++) {
            c->other[row][i] = c->fewer[row][i] = row < start[i] || row >= end[i] ? NEVER : ONE;
            c->more[row][i] = row + 1 < start[i] || row >= end[i] ? NEVER : ONE;
        }
}

#if defined(__x86_64__)
#include <immintrin.h>
#define TARGET __attribute__((target("ssse3")))
/* Turns 16 pieces of text into rows: out[j] gets letter j of each in 16 lanes, looked up in the table. `n` is rounded up to 16. */
TARGET static void spread(const uint8_t (*piece)[CELLS_ROWS + CELLS_BAND + 16], int64_t n, const __m128i table, CellRow *out, int lane) {
    const __m128i zero = _mm_setzero_si128();
    for (int64_t j = 0; j < n; j += 16) {
        __m128i a[16], b[16];
#pragma GCC unroll 16
        for (int i = 0; i < 16; i++) a[i] = _mm_shuffle_epi8(table, _mm_loadu_si128((const __m128i *)(const void *)(piece[i] + j)));
#pragma GCC unroll 4
        for (int step = 0; step < 4; step++) { /* like shuffling cards: after 4 times rows and columns have changed places */
#pragma GCC unroll 8
            for (int i = 0; i < 8; i++) b[2 * i] = _mm_unpacklo_epi8(a[i], a[i + 8]), b[2 * i + 1] = _mm_unpackhi_epi8(a[i], a[i + 8]);
#pragma GCC unroll 16
            for (int i = 0; i < 16; i++) a[i] = b[i];
        }
#pragma GCC unroll 16
        for (int i = 0; i < 16; i++) {
            _mm_store_si128((__m128i *)(void *)(out[j + i] + lane), _mm_unpacklo_epi8(a[i], zero));
            _mm_store_si128((__m128i *)(void *)(out[j + i] + lane + 8), _mm_unpackhi_epi8(a[i], zero));
        }
    }
}
static void spread_all(const Cells *c, int64_t n, const uint8_t table[16], CellRow *out, int lanes) {
    for (int lane = 0; lane < lanes; lane += 16) spread(c->bytes + lane, n, _mm_loadu_si128((const __m128i *)(const void *)table), out, lane);
}
#define VEC __m128i
#define LANES 8
#define NAME(x) x##_sse
#define LOAD(p) _mm_load_si128((const __m128i *)(const void *)(p))
#define STORE(p, v) _mm_store_si128((__m128i *)(void *)(p), v)
#define ALL(x) _mm_set1_epi16(x)
#define ADD(a, b) _mm_adds_epi16(a, b)
#define MIN(a, b) _mm_min_epi16(a, b)
#define CHANGED(d, text, letter, price) _mm_adds_epi16(d, _mm_and_si128(_mm_cmpeq_epi16(_mm_and_si128(text, letter), _mm_setzero_si128()), price))
#define UP_TO(a, b) ((uint32_t)_mm_movemask_epi8(_mm_packs_epi16(_mm_cmpgt_epi16(a, b), _mm_setzero_si128())) ^ 0xff)
#include "cells_template.h"
#undef TARGET
#undef VEC
#undef LANES
#undef NAME
#undef LOAD
#undef STORE
#undef ALL
#undef ADD
#undef MIN
#undef CHANGED
#undef UP_TO
#define TARGET __attribute__((target("avx2,bmi2")))
#define VEC __m256i
#define LANES 16
#define NAME(x) x##_avx2
#define LOAD(p) _mm256_load_si256((const __m256i *)(const void *)(p))
#define STORE(p, v) _mm256_store_si256((__m256i *)(void *)(p), v)
#define ALL(x) _mm256_set1_epi16(x)
#define ADD(a, b) _mm256_adds_epi16(a, b)
#define MIN(a, b) _mm256_min_epi16(a, b)
#define CHANGED(d, text, letter, price) _mm256_adds_epi16(d, _mm256_and_si256(_mm256_cmpeq_epi16(_mm256_and_si256(text, letter), _mm256_setzero_si256()), price))
#define UP_TO(a, b) ((uint32_t)_mm_movemask_epi8(_mm_packs_epi16(_mm256_castsi256_si128(_mm256_cmpgt_epi16(a, b)), _mm256_extracti128_si256(_mm256_cmpgt_epi16(a, b), 1))) ^ 0xffff)
#include "cells_template.h"
#undef TARGET
#undef VEC
#undef LANES
#undef NAME
#undef LOAD
#undef STORE
#undef ALL
#undef ADD
#undef MIN
#undef CHANGED
#undef UP_TO
#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
#define VEC __m512i
#define LANES 32
#define NAME(x) x##_avx512
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p, v) _mm512_storeu_si512(p, v)
#define ALL(x) _mm512_set1_epi16(x)
#define ADD(a, b) _mm512_adds_epi16(a, b)
#define MIN(a, b) _mm512_min_epi16(a, b)
#define CHANGED(d, text, letter, price) _mm512_mask_adds_epi16(d, _mm512_testn_epi16_mask(text, letter), d, price)
#define UP_TO(a, b) _mm512_cmple_epi16_mask(a, b)
#include "cells_template.h"
int cells_lanes(int level) { return level > 2 ? 32 : level > 1 ? 16 : level ? 8 : 0; }
#else
int cells_lanes(int level) { return (void)level, 0; }
#endif

double cells_time(int64_t m, int64_t n, int64_t k, int level) {
    const double cells = (double)(m * cells_band(m, n, k)), rows = (double)m;
    return level > 2 ? 800 + 6 * rows + 1.4 * cells : level > 1 ? 450 + 5 * rows + cells : 300 + 3 * rows + cells;
}

void cells_find(Cells *c, const Genome *g, const CellTask *t, int64_t k, int level) {
    static const uint8_t bit[16] = {1, 2, 4, 8}, same[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    const int lanes = cells_lanes(level);
    int64_t n = 0, m = 0;
    for (int i = 0; i < lanes; i++)
        if (t[i].q) n = max64(n, t[i].n), m = t[i].q->m;
    c->first = m - k;
    memset(c->hits, 0, sizeof c->hits);
    const int64_t band = cells_band(m, n, k);
    if (n < m - k) return;
#if defined(__x86_64__)
    for (int i = 0; i < lanes; i++) {
        memset(c->bytes[i], 0, (size_t)(m + 15) / 16 * 16);
        if (t[i].q) memcpy(c->bytes[i], t[i].q->set, (size_t)m);
    }
    spread_all(c, m, same, c->letter, lanes);
    for (int i = 0; i < lanes; i++) {
        memset(c->bytes[i], 4, (size_t)(n + 15) / 16 * 16); /* fits nothing */
        if (t[i].q) genome_codes(g, t[i].from, t[i].n, c->bytes[i]);
    }
    memset(c->text, 0, (size_t)k * sizeof *c->text);
    spread_all(c, n, bit, c->text + k, lanes);
    memset(c->text + k + n, 0, (size_t)k * sizeof *c->text);
    make_prices(c, t, lanes, m);
    (level > 2 ? run_avx512 : level > 1 ? run_avx2 : run_sse)(c, m, band, k);
#else
    (void)g, (void)band, (void)bit, (void)same;
#endif
}
