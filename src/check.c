/* See check.h. */
#include "check.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

void checker_init(Checker *c, const Genome *g, const Query *q, int64_t n, int64_t k) {
    *c = (Checker){.g = g, .q = q, .n = n, .k = k, .level = cpu_level()};
    c->last = xmalloc((size_t)n * sizeof *c->last);
    c->spent = xmalloc((size_t)n * sizeof *c->spent);
}

void checker_begin(Checker *c, int64_t from, int64_t to) {
    c->from = from;
    c->to = to;
    memset(c->last, -1, (size_t)c->n * sizeof *c->last);
    memset(c->spent, 0, (size_t)c->n * sizeof *c->spent);
}

static bool exact_part_there(const Query *q, const Seed *s, const uint8_t *packed, int64_t pos) {
    uint64_t want = 0;
    for (int i = 0; i < s->len; i++) want |= (uint64_t)__builtin_ctz(q->set[s->at - s->left + i]) << (2 * i);
    return !((genome_letters32(packed, pos - s->left) ^ want) << (64 - 2 * s->len));
}

/* --- comparing many at once ------------------------------------------------ */
#define ALWAYS_INLINE static inline __attribute__((always_inline))

#define WORD uint32_t
#define SIGNED int32_t
#define LANES 16
#define NAME(x) narrow_##x /* up to 32 letters */
#include "check_template.h"
#undef WORD
#undef SIGNED
#undef LANES
#undef NAME
#define WORD uint64_t
#define SIGNED int64_t
#define LANES 8
#define NAME(x) wide_##x /* up to 64 letters */
#include "check_template.h"

typedef uint32_t (*CompareFn)(const Rows *const *r, const int64_t *at, int64_t n, int64_t k, const uint8_t *packed);
#define COMPILE_ONE(NAME, TARGET, LAYOUT, ALIKE)                                                                       \
    TARGET static uint32_t NAME(const Rows *const *r, const int64_t *at, int64_t n, int64_t k, const uint8_t *packed) { \
        return LAYOUT##_compare(r, at, n, k, packed, ALIKE);                                                           \
    }
/* compare_<processor>[8 lanes?][all rows the same?] */
#define COMPILE_FOR(SUFFIX, TARGET)                                                                                    \
    COMPILE_ONE(narrow_##SUFFIX, TARGET, narrow, false)                                                                \
    COMPILE_ONE(narrow_alike_##SUFFIX, TARGET, narrow, true)                                                           \
    COMPILE_ONE(wide_##SUFFIX, TARGET, wide, false)                                                                    \
    COMPILE_ONE(wide_alike_##SUFFIX, TARGET, wide, true)                                                               \
    static const CompareFn compare_##SUFFIX[2][2] = {{narrow_##SUFFIX, narrow_alike_##SUFFIX},                         \
                                                     {wide_##SUFFIX, wide_alike_##SUFFIX}};
COMPILE_FOR(plain, )
#if defined(__x86_64__)
COMPILE_FOR(avx2, __attribute__((target("avx2,bmi2"))))
COMPILE_FOR(avx512, __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2"))))
static const CompareFn (*const compare[CPU_LEVELS])[2] = {compare_plain, compare_plain, compare_avx2, compare_avx512, compare_avx512};
#else
static const CompareFn (*const compare[CPU_LEVELS])[2] = {compare_plain, compare_plain, compare_plain, compare_plain, compare_plain};
#endif

uint32_t rows_compare(const Rows *const *rows, const int64_t *at, int lanes, int64_t n, int64_t k, const uint8_t *packed, int level) {
    bool alike = true;
    for (int i = 1; i < lanes; i++) alike &= rows[i] == rows[0];
    return compare[level][lanes == 8][alike](rows, at, n, k, packed);
}

/* --- survivors ------------------------------------------------------------ */
static void survivors_push(Survivors *s, uint32_t query, Window w) {
    s->s = grow(s->s, &s->cap, s->count + 1, sizeof *s->s);
    s->s[s->count++] = (Survivor){query, w};
}

void survivors_add(Survivors *s, uint32_t query, int64_t lo, int64_t hi) {
    Survivor *last = s->count ? &s->s[s->count - 1] : NULL;
    if (last && last->query == query && lo <= last->w.hi && hi >= last->w.lo)
        last->w = (Window){min64(lo, last->w.lo), max64(hi, last->w.hi)};
    else survivors_push(s, query, (Window){lo, hi});
}

static Window place(const Checker *c, const Candidate *x) {
    const Seed *s = x->seed;
    int64_t start = x->pos - s->at;
    return (Window){max64(start - s->before, 0), min64(start + c->q[s->query].m + s->after, c->g->letters)};
}

static bool known(const Checker *c, uint32_t query, Window w) {
    int32_t i = c->last[query];
    return i >= 0 && w.lo >= c->found.s[i].w.lo && w.hi <= c->found.s[i].w.hi;
}

static void survive(Checker *c, uint32_t query, Window w) {
    int32_t i = c->last[query];
    if (i >= 0 && w.lo <= c->found.s[i].w.hi && w.hi >= c->found.s[i].w.lo) {
        c->found.s[i].w = (Window){min64(w.lo, c->found.s[i].w.lo), max64(w.hi, c->found.s[i].w.hi)};
        return;
    }
    c->last[query] = (int32_t)c->found.count;
    survivors_push(&c->found, query, w);
}

typedef struct {
    int lanes, used;
    int64_t longest;
    uint32_t query[16];
    const Rows *rows[16];
    Rows section[16]; /* room for those that are part of a long query */
    int64_t at[16];
    Window whole[16]; /* what survives if the rows are found */
} Batch;

static void compare_batch(Checker *c, Batch *b) {
    if (!b->used) return;
    for (int i = b->used; i < b->lanes; i++) b->rows[i] = b->rows[0], b->at[i] = b->at[0];
    uint32_t may = rows_compare(b->rows, b->at, b->lanes, b->longest, c->k, c->g->packed, c->level);
    for (may &= (1u << b->used) - 1; may; may &= may - 1) {
        int i = __builtin_ctz(may);
        survive(c, b->query[i], b->whole[i]);
    }
    b->used = 0;
    b->longest = 0;
}

/* 64 letters of a longer query from letter `from` on. */
static Rows section(const Query *q, int64_t from) {
    Rows r = {.m = SECTION};
    int64_t w = from / 64;
    int shift = (int)(from % 64);
    for (int code = 0; code < 4; code++) {
        const uint64_t *eq = q->eq + code * q->words + w;
        r.high[code] = shift ? eq[0] >> shift | eq[1] << (64 - shift) : eq[0];
    }
    return r;
}

/* Puts a candidate with its window into a batch. Where a long query matches with
 * k errors, any section of it does, too; so only one around the seed is compared. */
static void compare_later(Checker *c, Batch *b, const Candidate *x, const Query *q, Window whole) {
    int i = b->used++;
    b->query[i] = x->seed->query;
    b->whole[i] = whole;
    Window w = whole;
    if (q->words == 1) {
        b->rows[i] = &q->rows;
    } else {
        int64_t from = min64(max64(x->seed->at + x->seed->letters / 2 - SECTION / 2, 0), q->m - SECTION), start = x->pos - x->seed->at + from;
        b->section[i] = section(q, from);
        b->rows[i] = i && b->query[i - 1] == b->query[i] && !memcmp(&b->section[i], &b->section[i - 1], sizeof(Rows)) ? b->rows[i - 1]
                                                                                                                      : &b->section[i];
        w = (Window){max64(start - c->k, whole.lo), min64(start + SECTION + c->k, whole.hi)};
    }
    b->at[i] = w.lo;
    b->longest = max64(b->longest, w.hi - w.lo);
    if (b->used == b->lanes) compare_batch(c, b);
}

void checker_flush(Checker *c) {
    Batch small = {.lanes = 16}, large = {.lanes = 8};
    for (int n = 0; n < c->waiting; n++) {
        const Candidate *x = &c->wait[n];
        const Seed *s = x->seed;
        const Query *q = &c->q[s->query];
        if (c->doubt && (s->word ^ (uint32_t)genome_letters32(c->g->packed, x->pos)) << (32 - 2 * s->letters)) c->wrong = true;
        if (s->len && (x->pos < s->left || !exact_part_there(q, s, c->g->packed, x->pos))) continue;
        Window w = place(c, x);
        if (w.hi - w.lo < q->m - c->k || known(c, s->query, w)) continue;
        if (q->words > 1 && c->k > SECTION_MOST_ERRORS) {
            survive(c, s->query, w);
            continue;
        }
        c->spent[s->query] += min64(q->m, SECTION) + 2 * c->k;
        if (c->spent[s->query] > (c->to - c->from) * 4) { /* comparing many at once is about 4 times as fast */
            survive(c, s->query, (Window){max64(c->from - q->m - c->k, 0), min64(c->to + q->m + c->k, c->g->letters)});
            continue;
        }
        compare_later(c, q->m <= 32 ? &small : &large, x, q, w);
    }
    compare_batch(c, &small);
    compare_batch(c, &large);
    c->waiting = 0;
}

static int by_place(const void *a, const void *b) {
    const Survivor *x = a, *y = b;
    if (x->query != y->query) return x->query < y->query ? -1 : 1;
    return (x->w.lo > y->w.lo) - (x->w.lo < y->w.lo);
}

void survivors_collect(Survivors *s, int threads, Windows *windows) {
    int64_t n = 0;
    for (int i = 0; i < threads; i++) n += s[i].count;
    Survivor *all = xmalloc((size_t)n * sizeof *all);
    n = 0;
    for (int i = 0; i < threads; i++) {
        if (s[i].count) memcpy(all + n, s[i].s, (size_t)s[i].count * sizeof *all);
        n += s[i].count;
        xfree(s[i].s);
        s[i] = (Survivors){0};
    }
    qsort(all, (size_t)n, sizeof *all, by_place);
    for (int64_t i = 0; i < n; i++) windows_add(&windows[all[i].query], all[i].w.lo, all[i].w.hi);
    xfree(all);
}

void checkers_finish(Checker *c, int threads, Windows *windows) {
    Survivors *s = xmalloc((size_t)threads * sizeof *s);
    for (int i = 0; i < threads; i++) {
        s[i] = c[i].found;
        xfree(c[i].last);
        xfree(c[i].spent);
    }
    survivors_collect(s, threads, windows);
    xfree(s);
}
