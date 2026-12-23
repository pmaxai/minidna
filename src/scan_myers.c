/* The scan method "lanes": Myers' algorithm on 4 to 64 parts of the genome at
 * once, for one query at a time. It works for every query and number of
 * errors, so it takes those that seeds don't help with.
 *
 * Each lane reads its part and the m + k letters before it. For every block
 * of letters it only remembers whether a hit may end there; that block with
 * its m + k letters before it becomes a window. */
#include "check.h"
#include "scan.h"
#include "util.h"
#include "wave.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { LANE = (1 << 13) + 256, /* letters per lane and task, more for long queries; with a power of 2
                                  all lanes would compete for the same few lines of the first cache */
       SETS = 2, MOST_LANES = 64, MOST_VEC = 64 };

typedef struct {
    const uint8_t *packed;
    int64_t letters, blocks; /* of the genome; per lane */
    int sets; /* for long queries: 1 or SETS */
    int64_t at[MOST_LANES];  /* where each lane begins, a multiple of the block; perhaps outside of the genome */
} Lanes;

#define JOIN_NOW(a, b) a##b
#define JOIN(a, b) JOIN_NOW(a, b)
#if defined(__x86_64__)
#include <immintrin.h>
#define LOAD16(p) _mm_loadu_si128((const __m128i *)(const void *)(p))
#endif
#define TARGET
#define LEVEL 0
#define VEC 16
#define FOR_LEVEL(x) x##_plain
#include "lanes_layouts.h"
typedef struct {
    void (*of_short[3])(const Query *q, const Lanes *l, int64_t k, uint64_t *hit); /* by size_of */
    void (*of_long)(const Query *q, const Lanes *l, int64_t k, void *state, uint64_t *hit);
} Compare;
#define COMPARE(level) {{tiny_short_##level, narrow_short_##level, wide_short_##level}, wide_long_##level}
#if defined(__x86_64__)
#define TARGET __attribute__((target("avx2,bmi2")))
#define LEVEL 2
#define VEC 32
#define FOR_LEVEL(x) x##_avx2
#include "lanes_layouts.h"
#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
#define LEVEL 3
#define VEC 64
#define FOR_LEVEL(x) x##_avx512
#include "lanes_layouts.h"
static const Compare compare[CPU_LEVELS] = {COMPARE(plain), COMPARE(plain), COMPARE(avx2), COMPARE(avx512), COMPARE(avx512)};
#else
static const Compare compare[CPU_LEVELS] = {COMPARE(plain), COMPARE(plain), COMPARE(plain), COMPARE(plain), COMPARE(plain)};
#endif
static const int vector_bytes[CPU_LEVELS] = {16, 16, 32, 64, 64};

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
    int sets, lanes, block; /* letters per block */
    int64_t lane, before; /* letters per lane, and those before it; multiples of block */
    int64_t each, tasks;  /* letters per task */
} Layout;

/* 0: up to 16 letters, so numbers of 16 bits are enough; 1: up to 32 letters; 2: more */
static int size_of(const Query *q) { return q->m <= 16 ? 0 : q->m <= 32 ? 1 : 2; }

static Layout layout(const Genome *g, const Query *q, int64_t k, int64_t piece) {
    int each = vector_bytes[cpu_level()] / (2 << size_of(q)); /* lanes per set */
    /* Where the letters before the lanes are most of the work, one set is
     * enough: two take a sixth less time for the same letters. */
    int sets = q->words > 1 && 2 * (q->m + k) * 5 > g->letters / each && !piece ? 1 : SETS;
    Layout y = {.sets = sets, .lanes = sets * each, .block = 8 << size_of(q)};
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
    Lanes l = {.sets = y.sets, .packed = c->g->packed, .letters = c->g->letters, .blocks = (y.lane + y.before) / y.block};
    for (int n = 0; n < y.lanes; n++) l.at[n] = (task - c->first[i]) * y.each + n * y.lane - y.before;
    /* whole reads, and room for the numbers of the blocks with a hit */
    uint64_t *hit = xmalloc((size_t)l.blocks * (sizeof *hit + sizeof(int32_t)));
    if (q->words == 1) compare[c->level].of_short[size_of(q)](q, &l, c->k, hit);
    else {
        char *memory = xmalloc((size_t)q->words * (3 * SETS) * MOST_VEC + 63);
        compare[c->level].of_long(q, &l, c->k, memory + (64 - (uintptr_t)memory % 64) % 64, hit);
        xfree(memory);
    }
    int32_t *some = (int32_t *)(void *)(hit + l.blocks);
    int64_t count = 0;
    for (int64_t b = y.before / y.block; b < l.blocks; b++) some[count] = (int32_t)b, count += hit[b] != 0;
    for (int n = 0; n < y.lanes; n++)
        for (int64_t j = 0; j < count; j++) {
            int64_t from = l.at[n] + some[j] * y.block; /* the hit ends in the block that begins here */
            if (hit[some[j]] >> n & 1 && from < c->g->letters)
                survivors_add(&c->found[worker], (uint32_t)i, max64(from - q->m - c->k, 0), min64(from + y.block, c->g->letters));
        }
    xfree(hit);
}

/* The time without looking for windows first: verify.c does everything. What
 * it needs for one hit does not count, as for the other methods. */
static double all_time(const Genome *g, const Query *q, int64_t k) {
    int level = cpu_level();
    if (wave_fits(q, level)) return wave_time(q, g->letters, k, level) - wave_time(q, min64(g->letters, q->m + 2 * k), k, level);
    return 4 * (double)min64(q->words, 1 + (2 * k + 40) / 64) * (double)g->letters;
}

/* The time with lanes. A hit in a long query is dear: all lanes compute all its rows. */
static double lanes_time(const Genome *g, const Query *q, int64_t k) {
    /* ns per letter and word, by size (the last: several words) and cpu_level() */
    static const double one[4][CPU_LEVELS] = {{.73, .73, .27, .165, .165}, {1.2, 1.2, .42, .245, .245}, {2.1, 2.1, .8, .46, .46}, {2.25, 2.25, .88, .54, .54}};
    Layout y = layout(g, q, k, 0);
    double words = (double)min64(q->words, 1 + (2 * k + 40) / 64), each = one[q->words > 1 ? 3 : size_of(q)][cpu_level()];
    double hit = each * (double)(y.lanes * q->m * (q->words - 1) / 2);
    return (q->words > 1 ? 1000 : 250) + each * words * (double)((y.lane + y.before) * y.lanes * y.tasks) + hit;
}

double scan_lanes_time(const Genome *g, const Query *q, int64_t k) { return fmin(lanes_time(g, q, k), all_time(g, q, k)); }

void scan_lanes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    Scan c = {.g = g, .q = q, .n = n, .k = o->k, .piece = o->piece, .level = cpu_level()};
    c.first = xcalloc((size_t)n + 1, sizeof *c.first);
    c.found = xcalloc((size_t)o->threads, sizeof *c.found);
    for (int64_t i = 0; i < n; i++) {
        bool all = !o->piece && all_time(g, &q[i], o->k) < lanes_time(g, &q[i], o->k);
        if (all) windows_add(&windows[i], 0, g->letters);
        c.first[i + 1] = c.first[i] + (all ? 0 : layout(g, &q[i], o->k, o->piece).tasks);
    }
    run_tasks(o->threads, c.first[n], do_part, &c);
    survivors_collect(c.found, o->threads, windows);
    xfree(c.found);
    xfree(c.first);
}
