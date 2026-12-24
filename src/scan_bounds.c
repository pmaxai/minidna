/* The scan method "bounds" for queries with exact letters: at every place where these stand, tables tell for up to 64
 * queries at once whether they could be found there (bounds.h), and the few that could are compared. Seeds
 * (scan_seeds.c) have to list all words with errors, so this is better when there are so many errors that nearly every
 * word of the genome is one of them. */
#include "anchors.h"
#include "bounds.h"
#include "check.h"
#include "rows.h"
#include "scan.h"
#include "util.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { CHUNK = 1 << 21, LONG_CHUNK = 1 << 23, BLOCK = 1 << 12, LEAST_FROM = 64 /* at places before it the words could begin before the genome */ };


/* Up to 64 queries whose exact letters are on the same side. */
typedef struct {
    Bounds bounds;
    int count;
    uint32_t query[BOUNDS_QUERIES];
} Group;

typedef struct {
    const Genome *g;
    const Query *q;
    int64_t k, chunk;
    int level;
    Anchor anchor[2]; /* on the left, on the right */
    Group *group[2];
    int64_t groups[2];
    Survivors *found; /* one per thread */
} Scan;

/* Places that wait for being compared. */
typedef struct {
    int used;
    int64_t longest;
    uint32_t query[16];
    const Rows *rows[16];
    int64_t at[16], errors[16];
    Window window[16];
} Batch;

static void compare(const Scan *c, Batch *b, Survivors *found) {
    if (!b->used) return;
    for (int i = b->used; i < 16; i++) b->rows[i] = b->rows[0], b->at[i] = b->at[0], b->errors[i] = c->k;
    uint32_t may = rows_compare(b->rows, b->at, b->errors, 16, b->longest, c->g->packed, c->level);
    for (may &= (1u << b->used) - 1; may; may &= may - 1) {
        int i = __builtin_ctz(may);
        survivors_add(found, b->query[i], b->window[i].lo, b->window[i].hi);
    }
    b->used = 0, b->longest = 0;
}

/* Where a query lies whose exact letters stand at this place. */
static Window window_at(const Scan *c, const Query *q, int64_t place) {
    int64_t most = q->m + c->k;
    int64_t lo = q->anchor.right ? place + q->exact_end - most : place - q->exact_start;
    return (Window){max64(lo, 0), min64(lo + most, c->g->letters)};
}

static void compare_later(const Scan *c, Batch *b, uint32_t query, int64_t place, Survivors *found) {
    const Query *q = &c->q[query];
    Window w = window_at(c, q, place);
    if (w.hi - w.lo < q->m - c->k) return;
    int i = b->used++;
    b->query[i] = query, b->rows[i] = &q->rows, b->at[i] = w.lo, b->errors[i] = c->k, b->window[i] = w;
    b->longest = max64(b->longest, w.hi - w.lo);
    if (b->used == 16) compare(c, b, found);
}

/* One group at n places, in the order of the genome. */
static void look_with(const Scan *c, const Group *group, bool right, int64_t from, uint32_t *place, int64_t n, Batch *batch, Survivors *found) {
    BoundsFound may[BLOCK + 1];
    int64_t i = 0;
    for (; i < n && from + place[i] < LEAST_FROM; i++)
        for (int x = 0; x < group->count; x++) compare_later(c, batch, group->query[x], from + place[i], found);
    int64_t before = right ? BOUNDS_WORDS * group->bounds.letters : 0;
    for (int64_t some; i < n; i += some) {
        some = min64(n - i, BLOCK);
        int64_t left = bounds_look(&group->bounds, c->g->packed, from - before, place + i, some, c->level, may);
        for (int64_t j = 0; j < left; j++)
            for (uint64_t x = may[j].queries; x; x &= x - 1) compare_later(c, batch, group->query[__builtin_ctzll(x)], from + may[j].place, found);
    }
}

static void do_chunk(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    const int64_t begin = task * c->chunk, end = min64(begin + c->chunk, c->g->letters);
    Batch batch = {0};
    for (int side = 0; side < 2; side++) {
        if (!c->groups[side]) continue;
        /* The tables of a group fill the second cache. So if there are several, each one looks at the whole piece before the next. */
        int64_t block = c->groups[side] > 1 ? c->chunk : BLOCK;
        uint32_t *place = xmalloc((size_t)(block + 64 + BOUNDS_ROOM) * sizeof *place);
        for (int64_t from = begin; from < end; from += block) {
            int64_t n = anchors_find(&c->anchor[side], c->g->packed, from, (min64(end - from, block) + 63) / 64 * 64, c->level, place);
            while (n && from + place[n - 1] >= end) n--;
            if (!n) continue;
            for (int i = 0; i < BOUNDS_ROOM; i++) place[n + i] = place[n - 1];
            for (int64_t i = 0; i < c->groups[side]; i++) look_with(c, &c->group[side][i], side, from, place, n, &batch, &c->found[worker]);
        }
        xfree(place);
    }
    compare(c, &batch, &c->found[worker]);
}

/* --- how long it takes ---------------------------------------------------- */
/* Nanoseconds, by cpu_level(): finding the exact letters, per letter of the genome; looking at a place, by letters per
 * word and queries per group; comparing one query; and per byte of the tables for making them. With several groups their tables have to be loaded
 * into the second cache again and again. */
static const double FIND[CPU_LEVELS] = {.34, .34, .21, .14, .07};
static const double LOOK[2][3][CPU_LEVELS] = {{{5.2, 3.3, 3.3, 3.6, 3.6}, {9, 5.3, 3.3, 3.5, 3.5}, {17, 8.4, 5.1, 3.7, 3.7}},
                                              {{5.8, 3.7, 3.7, 3.9, 3.9}, {9.7, 6.2, 4.5, 4.7, 4.7}, {15, 8.7, 6, 5.5, 5.5}}};
static const double COMPARE[CPU_LEVELS] = {48, 48, 32, 25, 20}, MAKE[CPU_LEVELS] = {2.3, 2.3, 1.4, 1, 1}, AGAIN[2] = {1.25, 1.6},
                    FIXED = 40000;

static double time_with(const Genome *g, const Query *q, int64_t n, int64_t k, int letters) {
    int level = cpu_level();
    double time = FIXED;
    for (int side = 0; side < 2; side++) {
        double places = anchor_of(q, n, side).share * (double)g->letters, last = 0, passes = 0;
        int64_t count = 0;
        const Query *before = NULL;
        for (int64_t i = 0; places > 0 && i < n; i++) {
            if (q[i].anchor.right != side) continue;
            count++;
            if (count == 1 || !seeds_alike(&q[i], before)) {
                double open = 0;
                for (int64_t j = q[i].exact_start; j < q[i].m - q[i].exact_end; j++) open += letter_weight(&q[i], j);
                last = bounds_guess(open, k, letters);
            }
            passes += last, before = &q[i];
        }
        if (!count) continue;
        time += (double)g->letters * FIND[level] + places * passes * COMPARE[level];
        double again = count > BOUNDS_QUERIES ? AGAIN[letters - BOUNDS_LEAST_LETTERS] : 1;
        for (; count > 0; count -= BOUNDS_QUERIES) {
            int size = count <= 16 ? 0 : count <= 32 ? 1 : 2;
            time += places * again * LOOK[letters - BOUNDS_LEAST_LETTERS][size][level] + (double)(BOUNDS_WORDS * 16 << size << 2 * letters) * MAKE[level];
        }
    }
    return time;
}

/* The better number of letters per word, or 0 if these queries can't be found this way. */
static int choose_letters(const Genome *g, const Query *q, int64_t n, int64_t k, double *time) {
    *time = INFINITY;
    if (k > BOUNDS_MOST_ERRORS) return 0;
    for (int64_t i = 0; i < n; i++)
        if (!query_has_exact(&q[i]) || q[i].m > 32) return 0;
    double six = time_with(g, q, n, k, 6), seven = time_with(g, q, n, k, 7);
    *time = fmin(six, seven);
    return six < seven ? 6 : 7;
}

double scan_bounds_time(const Genome *g, const Query *q, int64_t n, int64_t k) {
    double time;
    choose_letters(g, q, n, k, &time);
    return time;
}

/* --- all together --------------------------------------------------------- */
typedef struct {
    const Scan *scan;
    int letters;
} Tables;

static void make_tables(void *ctx, int64_t task, int worker) {
    (void)worker;
    const Tables *t = ctx;
    const Scan *c = t->scan;
    Group *group = task < c->groups[0] ? &c->group[0][task] : &c->group[1][task - c->groups[0]];
    const Query *q[BOUNDS_QUERIES];
    for (int i = 0; i < group->count; i++) q[i] = &c->q[group->query[i]];
    group->bounds = bounds_make(q, group->count, c->k, t->letters, 0, c->level);
}

void scan_bounds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    double time;
    int letters = choose_letters(g, q, n, o->k, &time);
    if (!letters) {
        scan_seeds(g, q, n, o, windows);
        return;
    }
    Scan c = {.g = g, .q = q, .k = o->k, .level = cpu_level()};
    Tables t = {&c, letters};
    for (int side = 0; side < 2; side++) {
        c.anchor[side] = anchor_of(q, n, side);
        c.group[side] = xcalloc((size_t)n / BOUNDS_QUERIES + 1, sizeof *c.group[side]);
        for (int64_t i = 0; i < n; i++) {
            if (q[i].anchor.right != side) continue;
            if (!c.groups[side] || c.group[side][c.groups[side] - 1].count == BOUNDS_QUERIES) c.groups[side]++;
            Group *last = &c.group[side][c.groups[side] - 1];
            last->query[last->count++] = (uint32_t)i;
        }
    }
    run_tasks(o->threads, c.groups[0] + c.groups[1], make_tables, &t);
    trace("bounds: tables for words of %d letters, %lld + %lld groups of queries", letters, (long long)c.groups[0], (long long)c.groups[1]);
    c.chunk = o->piece ? (o->piece + 63) / 64 * 64 : max64(c.groups[0], c.groups[1]) > 1 ? LONG_CHUNK : CHUNK;
    c.found = xcalloc((size_t)o->threads, sizeof *c.found);
    run_tasks(o->threads, (g->letters + c.chunk - 1) / c.chunk, do_chunk, &c);
    trace("scanned");
    survivors_collect(c.found, o->threads, windows);
    xfree(c.found);
    for (int side = 0; side < 2; side++) {
        for (int64_t i = 0; i < c.groups[side]; i++) bounds_free(&c.group[side][i].bounds);
        xfree(c.group[side]);
    }
}
