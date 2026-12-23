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
/* One query and one place per lane, Myers' algorithm in every lane. Written
 * with the vector types of gcc and clang, compiled for each kind of processor. */
#define ALWAYS_INLINE static inline __attribute__((always_inline))
#define DEFINE_COMPARE(NAME, WORD, SIGNED, LANES)                                                                      \
    typedef WORD NAME##_u __attribute__((vector_size(64)));                                                            \
    typedef SIGNED NAME##_s __attribute__((vector_size(64)));                                                          \
    /* bit i of the result: query q[i] may end within n letters behind at[i] */                                        \
    ALWAYS_INLINE uint32_t NAME(const Query *const *q, const int64_t *at, int64_t n, int64_t k, const uint8_t *packed) { \
        enum { BITS = 512 / LANES, PER_WORD = BITS / 2 };                                                              \
        NAME##_u eq[4], pv, mv = {0};                                                                                  \
        NAME##_s cost, least;                                                                                          \
        for (int i = 0; i < LANES; i++) {                                                                              \
            for (int c = 0; c < 4; c++) eq[c][i] = (WORD)(q[i]->high[c] >> (64 - BITS));                               \
            pv[i] = (WORD)~0ull << (BITS - q[i]->m);                                                                   \
            cost[i] = (SIGNED)q[i]->m;                                                                                 \
        }                                                                                                              \
        least = cost;                                                                                                  \
        for (int64_t j = 0; j < n; j += PER_WORD) {                                                                    \
            NAME##_u text;                                                                                             \
            for (int i = 0; i < LANES; i++) text[i] = (WORD)genome_letters32(packed, at[i] + j);                       \
            int64_t steps = n - j < PER_WORD ? n - j : PER_WORD;                                                       \
            for (int64_t s = 0; s < steps; s++, text >>= 2) {                                                          \
                NAME##_u one = -(text & 1), two = -(text >> 1 & 1);                                                    \
                NAME##_u low = eq[0] ^ ((eq[0] ^ eq[1]) & one), up = eq[2] ^ ((eq[2] ^ eq[3]) & one);                  \
                NAME##_u e = low ^ ((low ^ up) & two), xv = e | mv;                                                    \
                NAME##_u xh = (((e & pv) + pv) ^ pv) | e;                                                              \
                NAME##_u ph = mv | ~(xh | pv), mh = pv & xh;                                                           \
                cost += (NAME##_s)mh >> (BITS - 1); /* -1 where the last row went down */                              \
                cost -= (NAME##_s)ph >> (BITS - 1);                                                                    \
                ph <<= 1;                                                                                              \
                pv = mh << 1 | ~(xv | ph);                                                                             \
                mv = ph & xv;                                                                                          \
                NAME##_s less = (NAME##_s)(cost < least);                                                              \
                least = (cost & less) | (least & ~less);                                                               \
            }                                                                                                          \
        }                                                                                                              \
        uint32_t may = 0;                                                                                              \
        for (int i = 0; i < LANES; i++) may |= (uint32_t)(least[i] <= (SIGNED)k) << i;                                 \
        return may;                                                                                                    \
    }

DEFINE_COMPARE(compare16, uint32_t, int32_t, 16) /* up to 32 letters */
DEFINE_COMPARE(compare8, uint64_t, int64_t, 8)   /* up to 64 letters */

typedef uint32_t (*CompareFn)(const Query *const *q, const int64_t *at, int64_t n, int64_t k, const uint8_t *packed);
#define COMPILE_FOR(SUFFIX, TARGET)                                                                                    \
    TARGET static uint32_t compare16_##SUFFIX(const Query *const *q, const int64_t *at, int64_t n, int64_t k,          \
                                              const uint8_t *packed) { return compare16(q, at, n, k, packed); }        \
    TARGET static uint32_t compare8_##SUFFIX(const Query *const *q, const int64_t *at, int64_t n, int64_t k,           \
                                             const uint8_t *packed) { return compare8(q, at, n, k, packed); }
COMPILE_FOR(plain, )
#if defined(__x86_64__)
COMPILE_FOR(avx2, __attribute__((target("avx2,bmi2"))))
COMPILE_FOR(avx512, __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2"))))
static const CompareFn compare[4][2] = {{compare16_plain, compare8_plain}, {compare16_plain, compare8_plain},
                                        {compare16_avx2, compare8_avx2}, {compare16_avx512, compare8_avx512}};
#else
static const CompareFn compare[4][2] = {{compare16_plain, compare8_plain}, {compare16_plain, compare8_plain},
                                        {compare16_plain, compare8_plain}, {compare16_plain, compare8_plain}};
#endif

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
    int64_t start = x->pos - x->seed->at;
    return (Window){max64(start - c->k, 0), min64(start + c->q[x->seed->query].m + c->k, c->g->letters)};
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
    uint32_t query[16];
    const Query *q[16];
    int64_t at[16], longest;
} Batch;

static void compare_batch(Checker *c, Batch *b) {
    if (!b->used) return;
    for (int i = b->used; i < b->lanes; i++) b->q[i] = b->q[0], b->at[i] = b->at[0];
    uint32_t may = compare[c->level][b->lanes == 8](b->q, b->at, b->longest, c->k, c->g->packed);
    for (may &= (1u << b->used) - 1; may; may &= may - 1) {
        int i = __builtin_ctz(may);
        survive(c, b->query[i], (Window){b->at[i], min64(b->at[i] + b->q[i]->m + 2 * c->k, c->g->letters)});
    }
    b->used = 0;
    b->longest = 0;
}

void checker_flush(Checker *c) {
    Batch small = {.lanes = 16}, large = {.lanes = 8};
    for (int n = 0; n < c->waiting; n++) {
        const Candidate *x = &c->wait[n];
        const Seed *s = x->seed;
        const Query *q = &c->q[s->query];
        if (s->len && (x->pos < s->left || !exact_part_there(q, s, c->g->packed, x->pos))) continue;
        Window w = place(c, x);
        if (w.hi - w.lo < q->m - c->k || known(c, s->query, w)) continue;
        if (q->words > 1) {
            survive(c, s->query, w);
            continue;
        }
        c->spent[s->query] += q->m + 2 * c->k;
        if (c->spent[s->query] > (c->to - c->from) * 4) { /* comparing many at once is about 4 times as fast */
            survive(c, s->query, (Window){max64(c->from - q->m - c->k, 0), min64(c->to + q->m + c->k, c->g->letters)});
            continue;
        }
        Batch *b = q->m <= 32 ? &small : &large;
        int i = b->used++;
        b->query[i] = s->query;
        b->q[i] = q;
        b->at[i] = w.lo;
        b->longest = max64(b->longest, w.hi - w.lo);
        if (b->used == b->lanes) compare_batch(c, b);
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
        free(s[i].s);
        s[i] = (Survivors){0};
    }
    qsort(all, (size_t)n, sizeof *all, by_place);
    for (int64_t i = 0; i < n; i++) windows_add(&windows[all[i].query], all[i].w.lo, all[i].w.hi);
    free(all);
}

void checkers_finish(Checker *c, int threads, Windows *windows) {
    Survivors *s = xmalloc((size_t)threads * sizeof *s);
    for (int i = 0; i < threads; i++) {
        s[i] = c[i].found;
        free(c[i].last);
        free(c[i].spent);
    }
    survivors_collect(s, threads, windows);
    free(s);
}
