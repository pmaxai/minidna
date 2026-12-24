/* The scan method "bounds": at some places of the genome, tables tell for up to 64 queries at once whether they could be
 * found there (bounds.h), and the few that could are compared. Seeds (scan_seeds.c) have to list all words with errors,
 * so this is better when there are so many errors that nearly every word of the genome is one of them.
 *
 * If the queries have exact letters, the places are those where these stand (anchors.h). Else it is every step-th letter:
 * each hit reaches over one of them, at most step - 1 letters behind its start. */
#include "anchors.h"
#include "bounds.h"
#include "check.h"
#include "rows.h"
#include "scan.h"
#include "util.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { CHUNK = 1 << 21, LONG_CHUNK = 1 << 23, BLOCK = 1 << 12, LEAST_FROM = 64 /* at places before it the words could begin before the genome */ };


/* Up to 64 queries whose exact letters are on the same side. */
typedef struct {
    Bounds bounds;
    int count;
    uint32_t query[BOUNDS_QUERIES];
} Group;

/* What the tables look like; step 0: the queries have exact letters. */
typedef struct {
    int letters; /* per word */
    int step;
    bool again; /* with a second look */
} BoundsShape;

typedef struct {
    const Genome *g;
    const Query *q;
    BoundsShape shape;
    int64_t k, chunk;
    int level;
    Anchor anchor[2]; /* on the left, on the right */
    Group *group[2];
    int64_t groups[2]; /* without exact letters all are in the first one */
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

/* Where a query lies that may be found at this place. */
static Window window_at(const Scan *c, const Query *q, int64_t place) {
    int64_t most = q->m + c->k;
    if (c->shape.step) return (Window){max64(place - c->shape.step + 1, 0), min64(place + most, c->g->letters)};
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
    for (; right && i < n && from + place[i] < LEAST_FROM; i++)
        for (int x = 0; x < group->count; x++) compare_later(c, batch, group->query[x], from + place[i], found);
    for (int64_t some; i < n; i += some) {
        some = min64(n - i, BLOCK);
        int64_t left = bounds_look(&group->bounds, c->g->packed, from, place + i, some, c->level, may);
        for (int64_t j = 0; j < left; j++)
            for (uint64_t x = may[j].queries; x; x &= x - 1) compare_later(c, batch, group->query[__builtin_ctzll(x)], from + may[j].place, found);
    }
}

/* A piece of the genome at every step-th letter. */
static void look_everywhere(const Scan *c, int64_t begin, int64_t end, Batch *batch, Survivors *found) {
    const int64_t step = c->shape.step;
    uint32_t place[BLOCK + BOUNDS_ROOM];
    for (int i = 0; i < BLOCK + BOUNDS_ROOM; i++) place[i] = (uint32_t)(i * step);
    begin = (begin + step - 1) / step * step;
    for (int64_t i = 0; i < c->groups[0]; i++)
        for (int64_t from = begin; from < end; from += BLOCK * step) look_with(c, &c->group[0][i], false, from, place, min64((end - from + step - 1) / step, BLOCK), batch, found);
}

static void do_chunk(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    const int64_t begin = task * c->chunk, end = min64(begin + c->chunk, c->g->letters);
    Batch batch = {0};
    if (c->shape.step) look_everywhere(c, begin, end, &batch, &c->found[worker]);
    for (int side = 0; side < 2 && !c->shape.step; side++) {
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
 * word and queries per group, and once more; comparing one query; and per byte of the tables for making
 * them. With several groups their tables have to be loaded into the second cache again and again. */
static const double FIND[CPU_LEVELS] = {.34, .34, .21, .14, .07};
static const double LOOK[2][3][CPU_LEVELS] = {{{5.2, 3.3, 3.3, 3.6, 3.6}, {9, 5.3, 3.3, 3.5, 3.5}, {17, 8.4, 5.1, 3.7, 3.7}},
                                              {{5.8, 3.7, 3.7, 3.9, 3.9}, {9.7, 6.2, 4.5, 4.7, 4.7}, {15, 8.7, 6, 5.5, 5.5}}};
static const double LOOK_AGAIN[3][CPU_LEVELS] = {{6.3, 3.7, 3.6, 3.7, 3.7}, {11, 5.8, 4, 4, 4}, {17.5, 9, 7, 6, 6}};
static const double COMPARE[CPU_LEVELS] = {48, 48, 32, 22, 20}, MAKE[CPU_LEVELS] = {2.3, 2.3, 1.4, 1, 1}, AGAIN[2] = {1.25, 1.6}, FIXED = 40000;

/* How many of the queries pass at a place, on average: after one look, and at last. */
typedef struct {
    double first, last;
} Passes;

/* Looking at so many places with `count` queries. */
static double places_time(double places, int64_t count, Passes passes, BoundsShape s) {
    int level = cpu_level();
    /* in real genomes more pass than in random ones, which hardly matters if there are few places */
    double time = places * passes.last * COMPARE[level], again = count > BOUNDS_QUERIES && !s.step ? AGAIN[s.letters - BOUNDS_LEAST_LETTERS] : 1;
    for (int64_t left = count; left > 0; left -= BOUNDS_QUERIES) {
        int size = left <= 16 ? 0 : left <= 32 ? 1 : 2;
        time += places * again * LOOK[s.letters - BOUNDS_LEAST_LETTERS][size][level];
        time += (double)bounds_size(16 << size, s.letters, s.again) * MAKE[level];
        if (s.again) time += places * again * (1 - exp(-passes.first * (double)min64(left, BOUNDS_QUERIES) / (double)count)) * LOOK_AGAIN[size][level];
    }
    return time;
}

static double time_with(const Genome *g, const Query *q, int64_t n, int64_t k, BoundsShape s) {
    int64_t count[2] = {0, 0};
    double time = FIXED;
    Passes passes[2] = {{0}}, now = {0};
    for (int64_t i = 0; i < n; i++) {
        if (!i || !seeds_alike(&q[i], &q[i - 1])) {
            double letters = 0;
            for (int64_t j = q[i].exact_start; j < q[i].m - q[i].exact_end; j++) letters += letter_weight(&q[i], j);
            now.first = bounds_guess(letters, k, s.letters, s.step ? s.step - 1 : 0, false);
            now.last = s.again ? bounds_guess(letters, k, s.letters, s.step ? s.step - 1 : 0, true) : now.first;
        }
        int side = !s.step && q[i].anchor.right;
        count[side]++, passes[side].first += now.first, passes[side].last += now.last;
    }
    if (s.step) return time + places_time((double)g->letters / s.step, count[0], passes[0], s);
    for (int side = 0; side < 2; side++)
        if (count[side]) time += (double)g->letters * FIND[cpu_level()] + places_time(anchor_of(q, n, side).share * (double)g->letters, count[side], passes[side], s);
    return time;
}

/* The fastest shape. letters = 0: these queries can't be found this way. */
static BoundsShape choose_shape(const Genome *g, const Query *q, int64_t n, int64_t k, double *time) {
    static const int steps[] = {1, 2, 4};
    BoundsShape best = {0};
    *time = INFINITY;
    if (k > BOUNDS_MOST_ERRORS) return best;
    int64_t shortest = INT64_MAX;
    bool exact = query_has_exact(&q[0]); /* then all have */
    for (int64_t i = 0; i < n; i++) {
        if (q[i].m > 32) return best;
        shortest = min64(shortest, q[i].m);
    }
    for (int i = 0; i < 12; i++) {
        BoundsShape s = {BOUNDS_LEAST_LETTERS + i % 2, steps[i / 4], i / 2 % 2};
        if (exact && s.step > 1) break;
        if (exact) s.step = 0;
        if (s.step > shortest - k) break; /* a hit has to reach over one of the places */
        double now = time_with(g, q, n, k, s);
        if (now < *time) *time = now, best = s;
    }
    return best;
}

double scan_bounds_time(const Genome *g, const Query *q, int64_t n, int64_t k) {
    double time;
    choose_shape(g, q, n, k, &time);
    return time;
}

/* --- all together --------------------------------------------------------- */
static void make_tables(void *ctx, int64_t task, int worker) {
    (void)worker;
    const Scan *c = ctx;
    Group *group = task < c->groups[0] ? &c->group[0][task] : &c->group[1][task - c->groups[0]];
    const Query *q[BOUNDS_QUERIES];
    for (int i = 0; i < group->count; i++) q[i] = &c->q[group->query[i]];
    group->bounds = bounds_make(q, group->count, c->k, c->shape.letters, c->shape.step ? c->shape.step - 1 : 0, c->shape.again, c->level);
}

/* For tests and measurements: MINIDNA_WORDS=LETTERS,STEP[,0], if that is possible here; 0: without the second look. */
static BoundsShape given_or(BoundsShape chosen, const Query *q, int64_t n, int64_t k) {
    const char *given = setting("MINIDNA_WORDS");
    BoundsShape s;
    int again = 1;
    if (!given || sscanf(given, "%d,%d,%d", &s.letters, &s.step, &again) < 2 || s.letters < BOUNDS_LEAST_LETTERS || s.letters > BOUNDS_MOST_LETTERS) return chosen;
    s.again = again;
    if (!chosen.step) return (BoundsShape){s.letters, 0, s.again};
    for (int64_t i = 0; i < n; i++)
        if (s.step > q[i].m - k) return chosen;
    return s.step == 1 || s.step == 2 || s.step == 4 ? s : chosen;
}

void scan_bounds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    double time;
    BoundsShape shape = choose_shape(g, q, n, o->k, &time);
    if (shape.letters) shape = given_or(shape, q, n, o->k);
    if (!shape.letters) {
        scan_seeds(g, q, n, o, windows);
        return;
    }
    Scan c = {.g = g, .q = q, .shape = shape, .k = o->k, .level = cpu_level()};
    for (int side = 0; side < 2; side++) {
        c.anchor[side] = anchor_of(q, n, side);
        c.group[side] = xcalloc((size_t)n / BOUNDS_QUERIES + 1, sizeof *c.group[side]);
        for (int64_t i = 0; i < n; i++) {
            if ((!shape.step && q[i].anchor.right) != side) continue;
            if (!c.groups[side] || c.group[side][c.groups[side] - 1].count == BOUNDS_QUERIES) c.groups[side]++;
            Group *last = &c.group[side][c.groups[side] - 1];
            last->query[last->count++] = (uint32_t)i;
        }
    }
    run_tasks(o->threads, c.groups[0] + c.groups[1], make_tables, &c);
    trace("bounds: words of %d letters at every %d. position, %s, tables for %lld + %lld groups", shape.letters, shape.step, shape.again ? "two looks" : "one look", (long long)c.groups[0], (long long)c.groups[1]);
    c.chunk = o->piece ? (o->piece + 63) / 64 * 64 : !shape.step && max64(c.groups[0], c.groups[1]) > 1 ? LONG_CHUNK : CHUNK;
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
