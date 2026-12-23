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
    }
    for (int i = 0; i < n; i++)
        for (uint32_t j = a[i]; j < b[i]; j++) {
            int64_t pos = (int64_t)x->pos[j] * x->step;
            if (pos < l->g->letters) checker_add(check, &s[i], pos);
            else atomic_store(&l->damaged, true);
        }
    checker_flush(check);
}

/* The best cut for one query, whatever the word length. */
static Cut best_cut(const Query *q, int64_t k, const Index *x, int *letters) {
    Cut best = {0};
    double least = INFINITY;
    SeedCosts costs = {PER_WORD, PER_CANDIDATE, (double)x->count};
    /* Words made only of N are missing in the index. A word of 6 letters has 3
     * inside its part, so it could stand there only with 3 errors. */
    for (int n = min64(x->letters, 6); n <= x->letters; n++) {
        double cost;
        Cut cut = seeds_cut(q, k, n, x->step, &costs, &cost);
        if (cut.parts && cost < least) least = cost, best = cut, *letters = n;
    }
    return best;
}

/* Lists the words of a query if looking them up takes less than `limit` ns. */
static double list_words(const Genome *g, const Query *q, uint32_t number, int64_t k, double limit, Seeds *seeds, bool *damaged) {
    int letters = 0;
    int64_t before = seeds->count, places = 0;
    Cut cut = best_cut(q, k, &g->index, &letters);
    if (!cut.parts || cut.words * PER_WORD > limit) return INFINITY;
    seeds_list(seeds, q, number, k, cut, letters, g->index.step);
    for (int64_t i = before; i < seeds->count; i++) {
        uint32_t a, b;
        if (!find_word(&g->index, seeds->s[i].word, letters, &a, &b)) *damaged = true;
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
        }
        /* Reading ahead (128 KB at a time) only pays off when most of the file gets touched. */
        genome_expect(g, g->map && total / PER_CANDIDATE < (double)(g->map->size >> 17));
        run_tasks(o->threads, (seeds.count + GROUP - 1) / GROUP, do_group, &l);
        genome_expect(g, false);
        damaged = atomic_load(&l.damaged);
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
