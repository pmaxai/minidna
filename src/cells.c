/* See cells.h. */
#include "cells.h"
#include "util.h"
#include <string.h>

enum { ONE = 1 << CELLS_START_BITS, NEVER = INT16_MAX };
_Static_assert((CELLS_ROWS + 1) * ONE < NEVER, "a cost fits above the start");
_Static_assert((int)CELLS_LETTERS < (int)ONE, "a start fits");

/* Exact letters can neither be changed nor left out, and nothing may stand between them. */
static void set_lane(Cells *c, int lane, const Query *q) {
    if (c->q[lane] == q) return;
    c->q[lane] = q;
    for (int64_t i = 1; i <= q->m; i++) {
        bool start = i <= q->exact_start, end = i > q->m - q->exact_end;
        c->letter[i][lane] = q->set[i - 1];
        c->other[i][lane] = c->fewer[i][lane] = start || end ? NEVER : ONE;
        c->more[i][lane] = i < q->exact_start || end ? NEVER : ONE;
    }
}

#if defined(__x86_64__)
#include <immintrin.h>
#define TARGET __attribute__((target("ssse3")))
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

void cells_find(Cells *c, const Genome *g, const CellTask *t, int64_t k, int level) {
    static const int16_t bit[5] = {1, 2, 4, 8, 0};
    const int lanes = cells_lanes(level);
    int64_t n = 0, m = 0;
    for (int i = 0; i < lanes; i++)
        if (t[i].q) n = max64(n, t[i].n), m = t[i].q->m;
    memset(c->text, 0, (size_t)n * sizeof *c->text);
    memset(c->hits, 0, sizeof c->hits);
    for (int i = 0; i < lanes; i++) {
        if (!t[i].q) continue;
        uint8_t code[CELLS_LETTERS];
        set_lane(c, i, t[i].q);
        genome_codes(g, t[i].from, t[i].n, code);
        for (int64_t j = 0; j < t[i].n; j++) c->text[j][i] = bit[code[j]];
    }
#if defined(__x86_64__)
    (level > 2 ? run_avx512 : level > 1 ? run_avx2 : run_sse)(c, m, n, k);
#else
    (void)k, (void)m;
#endif
}
