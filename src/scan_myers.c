/* The scan method "lanes": Myers' algorithm on 8 or 16 parts of the genome at
 * once, for one query at a time. It works for every query and number of
 * errors, so it takes those that seeds don't help with.
 *
 * Each lane reads its part and the m + k letters before it. For every block
 * of letters it only remembers whether a hit may end there; that block with
 * its m + k letters before it becomes a window. */
#include "check.h"
#include "scan.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

enum { LANE = 1 << 13 }; /* letters per lane and task, more for long queries */

#define ALWAYS_INLINE static inline __attribute__((always_inline))

#define WORD uint32_t
#define SIGNED int32_t
#define LANES 16
#define NAME(x) narrow_##x
#include "lanes_template.h"
#undef WORD
#undef SIGNED
#undef LANES
#undef NAME
#define WORD uint64_t
#define SIGNED int64_t
#define LANES 8
#define NAME(x) wide_##x
#include "lanes_template.h"

typedef void (*LanesFn)(const Query *q, const int64_t *at, int64_t blocks, int64_t k, const uint8_t *packed, void *state,
                        uint32_t *hit);
#define COMPILE_FOR(SUFFIX, TARGET)                                                                                    \
    TARGET static void lanes16_##SUFFIX(const Query *q, const int64_t *at, int64_t blocks, int64_t k,                  \
                                        const uint8_t *packed, void *state, uint32_t *hit) {                           \
        (void)state;                                                                                                   \
        narrow_short(q, at, blocks, k, packed, hit);                                                                   \
    }                                                                                                                  \
    TARGET static void lanes8_##SUFFIX(const Query *q, const int64_t *at, int64_t blocks, int64_t k,                   \
                                       const uint8_t *packed, void *state, uint32_t *hit) {                            \
        if (q->words == 1) wide_short(q, at, blocks, k, packed, hit);                                                  \
        else wide_long(q, at, blocks, k, packed, state, hit);                                                          \
    }
COMPILE_FOR(plain, )
#if defined(__x86_64__)
COMPILE_FOR(avx2, __attribute__((target("avx2,bmi2"))))
COMPILE_FOR(avx512, __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2"))))
static const LanesFn compare[4][2] = {{lanes16_plain, lanes8_plain}, {lanes16_plain, lanes8_plain},
                                      {lanes16_avx2, lanes8_avx2}, {lanes16_avx512, lanes8_avx512}};
#else
static const LanesFn compare[4][2] = {{lanes16_plain, lanes8_plain}, {lanes16_plain, lanes8_plain},
                                      {lanes16_plain, lanes8_plain}, {lanes16_plain, lanes8_plain}};
#endif

typedef struct {
    const Genome *g;
    const Query *q;
    int64_t *first; /* first[i] .. first[i + 1]: the tasks of query i */
    int64_t n, k, piece;
    int level;
    Survivors *found; /* one per thread */
} Scan;

/* How the genome is cut for a query. */
typedef struct {
    int lanes, block; /* letters per block */
    int64_t lane;     /* letters per lane, without those before it; a multiple of block */
} Layout;

static Layout layout(const Query *q, int64_t k, int64_t piece) {
    Layout y = {q->m <= 32 ? 16 : 8, q->m <= 32 ? 16 : 32, 0};
    int64_t lane = piece ? piece : max64(LANE, 16 * (q->m + k));
    y.lane = (lane + y.block - 1) / y.block * y.block;
    return y;
}

static void do_part(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    int64_t i = 0;
    while (c->first[i + 1] <= task) i++;
    const Query *q = &c->q[i];
    Layout y = layout(q, c->k, c->piece);
    int64_t before = (q->m + c->k + y.block - 1) / y.block * y.block, blocks = (y.lane + before) / y.block;
    int64_t from = (task - c->first[i]) * y.lanes * y.lane, at[16], start[16];
    for (int l = 0; l < y.lanes; l++) {
        /* lanes that would begin outside the genome read something harmless instead */
        start[l] = from + l * y.lane - before;
        at[l] = start[l] >= 0 && start[l] + before + y.lane <= c->g->letters ? start[l] : -1;
    }
    uint32_t *hit = xmalloc((size_t)blocks * sizeof *hit), usable = 0;
    for (int l = 0; l < y.lanes; l++) {
        if (at[l] >= 0) usable |= 1u << l;
        else at[l] = 0;
    }
    if (usable) {
        size_t size = (size_t)q->words * 2 * 64;
        void *state = aligned_alloc(64, size);
        if (!state) state = xmalloc(SIZE_MAX); /* reports it */
        compare[c->level][q->m > 32](q, at, blocks, c->k, c->g->packed, state, hit);
        free(state);
    }
    for (int l = 0; l < y.lanes; l++) {
        int64_t a = from + l * y.lane, b = min64(a + y.lane, c->g->letters);
        if (a >= c->g->letters) break;
        if (!(usable >> l & 1)) { /* at the ends of the genome: verify.c does it all */
            survivors_add(&c->found[worker], (uint32_t)i, max64(a - q->m - c->k, 0), b);
            continue;
        }
        for (int64_t n = before / y.block; n < blocks; n++)
            if (hit[n] >> l & 1) {
                int64_t end = start[l] + (n + 1) * y.block;
                survivors_add(&c->found[worker], (uint32_t)i, max64(end - y.block - q->m - c->k, 0), end);
            }
    }
    free(hit);
}

/* Too short for all lanes to be used: then query.c is as fast. */
static bool too_short(const Genome *g, const Query *q, int64_t k) { return g->letters < 64 * (q->m + k); }

double scan_lanes_time(const Genome *g, const Query *q, int64_t k) {
    static const double narrow[4] = {1.3, 1.3, .6, .42}, wide[4] = {2.6, 2.6, 1.2, .7}; /* ns per letter, by cpu_level() */
    if (too_short(g, q, k)) return 2.2 * (double)q->words * (double)g->letters;
    double words = (double)min64(q->words, 1 + (2 * k + 40) / 64);
    return (q->m <= 32 ? narrow : wide)[cpu_level()] * words * (double)g->letters;
}

void scan_lanes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    Scan c = {.g = g, .q = q, .n = n, .k = o->k, .piece = o->piece, .level = cpu_level()};
    c.first = xcalloc((size_t)n + 1, sizeof *c.first);
    c.found = xcalloc((size_t)o->threads, sizeof *c.found);
    for (int64_t i = 0; i < n; i++) {
        Layout y = layout(&q[i], o->k, o->piece);
        int64_t each = y.lanes * y.lane;
        bool all = !o->piece && too_short(g, &q[i], o->k);
        if (all) windows_add(&windows[i], 0, g->letters);
        c.first[i + 1] = c.first[i] + (all ? 0 : (g->letters + each - 1) / each);
    }
    run_tasks(o->threads, c.first[n], do_part, &c);
    survivors_collect(c.found, o->threads, windows);
    free(c.found);
    free(c.first);
}
