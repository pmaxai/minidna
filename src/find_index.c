/* Finding windows with the seed index: the words of a query (seeds.h) are
 * looked up instead of searched for. The index tells how many places there
 * are to check, so for each query the faster way, index or scan, is known
 * before the work begins. */
#include "check.h"
#include "scan.h"
#include "util.h"
#include <math.h>
#include <stdatomic.h>
#include <stdlib.h>

/* Nanoseconds, see scan_seeds.c. A place found with the index is usually not
 * in the cache, which the scan has already paid for. */
static const double PER_WORD = 30, PER_CANDIDATE = 40;
enum { GROUP = 64 }; /* words per task */

typedef struct {
    const Genome *g;
    const Seeds *seeds;
    Checker *check;
    atomic_bool damaged;
} Lookup;

/* The part of `pos` for a word; false if the file is damaged. */
static bool find_word(const Index *x, uint32_t word, int letters, uint32_t *a, uint32_t *b) {
    uint32_t w = genome_word_first_high(word, letters);
    int more = 2 * (x->letters - letters);
    *a = x->first[(uint64_t)w << more];
    *b = x->first[((uint64_t)w + 1) << more];
    return *a <= *b && *b <= x->count;
}

static bool readable(const Genome *g, uint32_t i) { return (int64_t)g->index.pos[i] * g->index.step < g->letters; }

/* The first letters of the word at the position pos[i], as many as `like` has, comparable by size. */
static uint32_t word_of(const Genome *g, uint32_t i, const Seed *like) {
    return genome_word_first_high((uint32_t)genome_letters32(g->packed, (int64_t)g->index.pos[i] * g->index.step), like->letters);
}

/* The positions are sorted by their words. So if those next to the ones of a
 * word belong to a smaller and to a larger word, none is missing. (Those of the
 * word itself are compared by the checker.) */
static bool complete(const Genome *g, const Seed *s, uint32_t a, uint32_t b) {
    uint32_t word = genome_word_first_high(s->word, s->letters);
    if (a > 0 && !(readable(g, a - 1) && word_of(g, a - 1, s) < word)) return false;
    return b == g->index.count || (readable(g, b) && word_of(g, b, s) > word);
}

static void do_group(void *ctx, int64_t task, int worker) {
    Lookup *l = ctx;
    const Index *x = &l->g->index;
    Checker *check = &l->check[worker];
    const Seed *s = l->seeds->s + task * GROUP;
    int n = (int)min64(GROUP, l->seeds->count - task * GROUP);
    uint32_t a[GROUP], b[GROUP];
    for (int i = 0; i < n; i++) {
        if (!find_word(x, s[i].word, s[i].letters, &a[i], &b[i])) {
            atomic_store(&l->damaged, true);
            return;
        }
        __builtin_prefetch(x->pos + a[i]);
        __builtin_prefetch(x->pos + b[i]);
    }
    for (int i = 0; i < n; i++) {
        if (a[i] > 0 && readable(l->g, a[i] - 1)) __builtin_prefetch(l->g->packed + (int64_t)x->pos[a[i] - 1] * x->step / 4);
        if (b[i] < x->count && readable(l->g, b[i])) __builtin_prefetch(l->g->packed + (int64_t)x->pos[b[i]] * x->step / 4);
    }
    for (int i = 0; i < n; i++)
        if (!complete(l->g, &s[i], a[i], b[i])) {
            atomic_store(&l->damaged, true);
            return;
        }
    for (int i = 0; i < n; i++)
        for (uint32_t j = a[i]; j < b[i]; j++) {
            int64_t pos = (int64_t)x->pos[j] * x->step;
            if (pos < l->g->letters) checker_add(check, &s[i], pos);
            else atomic_store(&l->damaged, true);
        }
    checker_flush(check);
}

/* Lists the words of a query if looking them up takes less than `limit` ns. */
static double list_words(const Genome *g, const Query *q, uint32_t number, int64_t k, double limit, Seeds *seeds, bool *damaged) {
    const Index *x = &g->index;
    int64_t before = seeds->count, places = 0;
    /* Open words have at least 4 letters inside their part and at most 2 errors, so
     * they are never made only of N, which the index leaves out. */
    Shape shape = {x->letters, x->step, true};
    double cost;
    Cut cut = seeds_cut(q, k, shape, &(SeedCosts){PER_WORD, PER_CANDIDATE, (double)x->count}, &cost);
    if (!cut.parts || cut.words * PER_WORD > limit) return INFINITY;
    seeds_list(seeds, q, number, k, cut, shape);
    for (int64_t i = before; i < seeds->count; i++) {
        uint32_t a, b;
        if (!find_word(x, seeds->s[i].word, seeds->s[i].letters, &a, &b)) *damaged = true;
        else places += b - a;
    }
    double time = PER_WORD * (double)(seeds->count - before) + PER_CANDIDATE * (double)places;
    if (time > limit) seeds->count = before;
    return time > limit ? INFINITY : time;
}

bool find_with_index(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, double scan_time, Windows *windows,
                     bool *found) {
    Seeds seeds = {0};
    bool damaged = false;
    double total = 0;
    /* A scan serves all queries at once. So the index is used for the queries
     * that it answers quickly, and for the others if none is really slow. */
    for (int round = 0; round < 2 && !damaged; round++) {
        double limit = round ? scan_time / (double)n : scan_time;
        int64_t left_out = 0;
        seeds.count = 0;
        total = 0;
        for (int64_t i = 0; i < n && !damaged; i++) {
            double time = list_words(g, &q[i], (uint32_t)i, o->k, limit, &seeds, &damaged);
            found[i] = time < INFINITY;
            if (found[i]) total += time;
            else left_out++;
            if (!round && (left_out || total > scan_time)) break;
        }
        if (!left_out && total <= scan_time) break;
    }
    trace("index: %lld words, %.3f ms expected, scan %.3f ms", (long long)seeds.count, total / 1e6, scan_time / 1e6);
    if (!damaged && seeds.count) {
        Lookup l = {.g = g, .seeds = &seeds, .check = xmalloc((size_t)o->threads * sizeof *l.check)};
        atomic_init(&l.damaged, false);
        for (int i = 0; i < o->threads; i++) {
            checker_init(&l.check[i], g, q, n, o->k);
            checker_begin(&l.check[i], 0, g->letters);
            l.check[i].doubt = true;
        }
        /* Reading ahead (128 KB at a time) only pays off when most of the file gets touched. */
        genome_expect(g, g->map && total / PER_CANDIDATE < (double)(g->map->size >> 17));
        run_tasks(o->threads, (seeds.count + GROUP - 1) / GROUP, do_group, &l);
        genome_expect(g, false);
        damaged = atomic_load(&l.damaged);
        for (int i = 0; i < o->threads; i++) damaged |= l.check[i].wrong;
        Windows *unused = damaged ? xcalloc((size_t)n, sizeof *unused) : NULL;
        checkers_finish(l.check, o->threads, damaged ? unused : windows);
        for (int64_t i = 0; damaged && i < n; i++) xfree(unused[i].w);
        xfree(unused);
        xfree(l.check);
        trace("looked up");
    }
    xfree(seeds.s);
    for (int64_t i = 0; damaged && i < n; i++) found[i] = false;
    return !damaged;
}
