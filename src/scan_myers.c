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

typedef struct {
    const uint8_t *packed;
    int64_t letters, blocks; /* of the genome; per lane */
    int64_t at[16];          /* where each lane begins, perhaps outside of the genome */
} Lanes;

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

typedef void (*LanesFn)(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit);
#define COMPILE_FOR(SUFFIX, TARGET)                                                                                    \
    TARGET static void lanes16_##SUFFIX(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit) {       \
        (void)state;                                                                                                   \
        narrow_short(q, l, k, hit);                                                                                    \
    }                                                                                                                  \
    TARGET static void lanes8_##SUFFIX(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit) {        \
        if (q->words == 1) wide_short(q, l, k, hit);                                                                   \
        else wide_long(q, l, k, state, hit);                                                                           \
    }
COMPILE_FOR(plain, )
#if defined(__x86_64__)
COMPILE_FOR(avx2, __attribute__((target("avx2,bmi2"))))
COMPILE_FOR(avx512, __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2"))))
static const LanesFn compare[CPU_LEVELS][2] = {{lanes16_plain, lanes8_plain}, {lanes16_plain, lanes8_plain},
                                               {lanes16_avx2, lanes8_avx2}, {lanes16_avx512, lanes8_avx512},
                                               {lanes16_avx512, lanes8_avx512}};
#else
static const LanesFn compare[CPU_LEVELS][2] = {{lanes16_plain, lanes8_plain}, {lanes16_plain, lanes8_plain},
                                               {lanes16_plain, lanes8_plain}, {lanes16_plain, lanes8_plain},
                                               {lanes16_plain, lanes8_plain}};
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
    int lanes, block;     /* letters per block */
    int64_t lane, before; /* letters per lane, and those before it; multiples of block */
    int64_t each, tasks;  /* letters per task */
} Layout;

static Layout layout(const Genome *g, const Query *q, int64_t k, int64_t piece) {
    Layout y = {.lanes = q->m <= 32 ? 16 : 8, .block = q->m <= 32 ? 16 : 32};
    /* a short genome gets shorter lanes, so that all are used */
    int64_t lane = piece ? piece : min64(max64(LANE, 16 * (q->m + k)), g->letters / y.lanes + 1);
    y.lane = (lane + y.block - 1) / y.block * y.block;
    y.before = (q->m + k + y.block - 1) / y.block * y.block;
    y.each = y.lanes * y.lane;
    y.tasks = (g->letters + y.each - 1) / y.each;
    return y;
}

static void do_part(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    int64_t i = 0;
    while (c->first[i + 1] <= task) i++;
    const Query *q = &c->q[i];
    Layout y = layout(c->g, q, c->k, c->piece);
    Lanes l = {.packed = c->g->packed, .letters = c->g->letters, .blocks = (y.lane + y.before) / y.block};
    for (int n = 0; n < y.lanes; n++) l.at[n] = (task - c->first[i]) * y.each + n * y.lane - y.before;
    uint32_t *hit = xmalloc((size_t)l.blocks * sizeof *hit);
    char *memory = q->words > 1 ? xmalloc((size_t)q->words * 2 * 64 + 63) : NULL;
    compare[c->level][q->m > 32](q, &l, c->k, memory + (64 - (uintptr_t)memory % 64) % 64, hit);
    xfree(memory);
    for (int n = 0; n < y.lanes; n++)
        for (int64_t b = y.before / y.block; b < l.blocks; b++) {
            int64_t from = l.at[n] + b * y.block; /* the hit ends in the block that begins here */
            if (hit[b] >> n & 1 && from < c->g->letters)
                survivors_add(&c->found[worker], (uint32_t)i, max64(from - q->m - c->k, 0), min64(from + y.block, c->g->letters));
        }
    xfree(hit);
}

double scan_lanes_time(const Genome *g, const Query *q, int64_t k) {
    static const double narrow[CPU_LEVELS] = {1.3, 1.3, .6, .42, .42}, wide[CPU_LEVELS] = {2.6, 2.6, 1.2, .7, .7}; /* ns per letter, by cpu_level() */
    Layout y = layout(g, q, k, 0);
    double words = (double)min64(q->words, 1 + (2 * k + 40) / 64);
    return (q->m <= 32 ? narrow : wide)[cpu_level()] * words * (double)((y.lane + y.before) * y.lanes * y.tasks);
}

/* Then query.c, one letter at a time, is faster. */
static bool too_short(const Genome *g, const Query *q, int64_t k) {
    return 4 * (double)min64(q->words, 1 + (2 * k + 40) / 64) * (double)g->letters < scan_lanes_time(g, q, k) + 250;
}

void scan_lanes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    Scan c = {.g = g, .q = q, .n = n, .k = o->k, .piece = o->piece, .level = cpu_level()};
    c.first = xcalloc((size_t)n + 1, sizeof *c.first);
    c.found = xcalloc((size_t)o->threads, sizeof *c.found);
    for (int64_t i = 0; i < n; i++) {
        bool all = !o->piece && too_short(g, &q[i], o->k);
        if (all) windows_add(&windows[i], 0, g->letters);
        c.first[i + 1] = c.first[i] + (all ? 0 : layout(g, &q[i], o->k, o->piece).tasks);
    }
    run_tasks(o->threads, c.first[n], do_part, &c);
    survivors_collect(c.found, o->threads, windows);
    xfree(c.found);
    xfree(c.first);
}
