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
#include <string.h>

/* Nanoseconds, see scan_seeds.c. A place found with the index is usually not
 * in the cache, which the scan has already paid for. */
static const double PER_WORD = 170; /* listing it, too */
static const double PER_PLACE[CPU_LEVELS] = {30, 30, 21, 17, 14}, PER_COMPARE[CPU_LEVELS] = {50, 50, 34, 25, 22};
enum { GROUP = 64 }; /* words per task */
static const double FASTEST_SCAN = .02, USUAL_SCAN = .3; /* per letter */
enum { FEW = 20, NOT_SHORT = 1000000 }; /* for so few queries in so many letters the words are listed before the time of a scan is known */

/* A place in a genome that is larger than the caches takes longer: for 775 MB
 * (3.1 billion letters) nearly twice as long as for 25 MB. */
static double per_place(const Genome *g) {
    return PER_PLACE[cpu_level()] + 2.6 * fmax(0, log2((double)g->letters / 4 / (32 << 20)));
}

/* The system maps a file's pages, 16 at a time, when they are used for the first time. */
static double mapping_time(const Genome *g, double words, double places) {
    static const double PER_FAULT = 1000, AT_ONCE = 65536;
    if (!g->map) return 0;
    double pages = (double)g->map->size / AT_ONCE;
    return PER_FAULT * pages * (1 - exp(-(2 * words + places) / pages));
}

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
    return genome_word_first_high((uint32_t)genome_letters29(g->packed, (int64_t)g->index.pos[i] * g->index.step), like->ref.letters);
}

/* The positions are sorted by their words. So if those next to the ones of a
 * word belong to a smaller and to a larger word, none is missing. (Those of the
 * word itself are compared by the checker.) */
static bool complete(const Genome *g, const Seed *s, uint32_t a, uint32_t b) {
    uint32_t word = genome_word_first_high(s->word, s->ref.letters);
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
        if (!find_word(x, s[i].word, s[i].ref.letters, &a[i], &b[i])) {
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
    for (int i = 0; i < n; i++) {
        int64_t before = l->seeds->part[s[i].ref.part].start + s[i].ref.offset + check->k; /* where the letters begin that will be needed */
        for (uint32_t j = a[i]; j < b[i]; j++) {
            int64_t pos = (int64_t)x->pos[j] * x->step;
            if (pos >= l->g->letters) {
                atomic_store(&l->damaged, true);
                break;
            }
            const uint8_t *text = l->g->packed + max64(pos - before, 0) / 4;
            __builtin_prefetch(text);
            __builtin_prefetch(text + 15); /* what a query of 32 letters needs may go on in the next cache line */
            checker_add(check, s[i], pos);
        }
    }
    checker_flush(check);
}

static bool all_alike(const Query *q, int64_t n) {
    for (int64_t i = 1; i < n; i++)
        if (!seeds_alike(&q[i], &q[0])) return false;
    return true;
}

/* Listing words only to see that there are too many takes long, too. So a query
 * is given up when the estimate is this much above the limit. */
static const double SURELY = 1.2;

/* Lists the words of a query if looking them up takes less than `limit` ns (and by
 * estimate less than `share`), and returns that time. *estimate gets the time expected before listing them, which may be
 * infinite if it is more than `share`, unless `exactly` is set: cutting is faster with a limit.
 *
 * The limit is the time of a scan, which is estimated as if the genome were
 * random. In a real one, repeats make more places, and the index knows them
 * all; but a scan would have to check them, too, though faster, because it
 * meets them in order. So half of what goes beyond the estimate counts. */
static double list_words(const Genome *g, const Query *q, uint32_t number, int64_t k, double limit, double share, bool exactly, Seeds *seeds, double *estimate,
                         bool *damaged) {
    const Index *x = &g->index;
    int64_t before = seeds->count;
    /* Open words hold at least one letter of their part without an error, so they
     * never stand where there is only N, which the index leaves out. */
    const SeedCosts costs = {.per_word = PER_WORD, .per_place = per_place(g), .per_compare = PER_COMPARE[cpu_level()], .positions = (double)x->count};
    const Shape shape = {.letters = x->letters, .step = x->step, .open = true, .place = costs.positions / exp2(2 * x->letters) * costs.per_place / PER_WORD};
    Cut cut = seeds_cut(q, k, shape, &costs, exactly ? INFINITY : share * SURELY, estimate);
    if (!cut.parts || cut.words * PER_WORD > limit || *estimate > share * SURELY) return INFINITY;
    seeds_list(seeds, NULL, q, number, k, cut, shape);
    /* where an exact part has further letters, hardly any place needs the real check */
    double time = 0, exact = costs.per_place * .8;
    for (int64_t i = before; i < seeds->count; i++) {
        uint32_t a, b;
        if (!find_word(x, seeds->s[i].word, seeds->s[i].ref.letters, &a, &b)) *damaged = true;
        else time += PER_WORD + (double)(b - a) * (seeds->part[seeds->s[i].ref.part].exact ? exact : cut.check);
    }
    if (time > *estimate) time = (time + *estimate) / 2;
    if (time > limit) seeds->count = before;
    return time > limit ? INFINITY : time;
}

/* Lists the words of all queries whose lookup takes less than `limit` ns, and
 * says which these are. Returns the time for them; *left_out counts the others.
 * With `all`, it gives up as soon as it is clear that not all of them together
 * do; *left_out is n when that is so because of the usual query, not of a few. */
static double list_queries(const Genome *g, const Query *q, int64_t n, int64_t k, double limit, bool all, Seeds *seeds, bool *found,
                           int64_t *left_out, bool *damaged) {
    enum { SAMPLE = 8 };
    double total = 0, expected = 0, share = all && all_alike(q, n) ? limit / (double)n : limit;
    seeds->count = *left_out = 0;
    for (int64_t i = 0; i < n && !*damaged; i++) {
        double estimate, time = list_words(g, &q[i], (uint32_t)i, k, limit, share, all && n >= SAMPLE, seeds, &estimate, damaged);
        found[i] = time < INFINITY;
        if (found[i]) total += time;
        else ++*left_out;
        expected += estimate;
        if (!all) continue;
        if (i + 1 >= SAMPLE && expected * (double)n / (double)(i + 1) > limit * SURELY) {
            *left_out = n;
            return INFINITY;
        }
        if (*left_out || total > limit) return INFINITY;
    }
    return total;
}

/* How many places the words lead to. */
static double count_places(const Index *x, const Seeds *s) {
    double n = 0;
    uint32_t a, b;
    for (int64_t i = 0; i < s->count; i++)
        if (find_word(x, s->s[i].word, s->s[i].ref.letters, &a, &b)) n += b - a;
    return n;
}

/* The expected time of a scan for the queries that are not found. */
static double rest_time(const Genome *g, const Query *q, int64_t n, int64_t k, const bool *found, ChooseFn choose_scan) {
    Query *rest = xmalloc((size_t)n * sizeof *rest);
    int64_t left = 0;
    for (int64_t i = 0; i < n; i++)
        if (!found[i]) rest[left++] = q[i];
    double time = left ? choose_scan(g, rest, left, k).time : 0;
    xfree(rest);
    return time;
}

bool find_with_index(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, ChooseFn choose_scan, Windows *windows,
                     bool *found, Chosen *chosen) {
    Seeds seeds = {0};
    bool damaged = false;
    int64_t left_out = 0;
    /* If looking up takes less than any scan, estimating the time of one would only take longer. */
    double scan = INFINITY, total = INFINITY, places = 0;
    if (n <= FEW && g->letters >= NOT_SHORT) total = list_queries(g, q, n, o->k, USUAL_SCAN * (double)g->letters, true, &seeds, found, &left_out, &damaged);
    if (total > FASTEST_SCAN * (double)g->letters && !damaged) {
        *chosen = choose_scan(g, q, n, o->k);
        scan = chosen->time;
        if (total == INFINITY) total = list_queries(g, q, n, o->k, scan, true, &seeds, found, &left_out, &damaged);
        places = damaged || total == INFINITY ? 0 : count_places(&g->index, &seeds);
        total += mapping_time(g, (double)seeds.count, places);
    } else if (!damaged) places = count_places(&g->index, &seeds);
    if (left_out == n || (total == INFINITY && all_alike(q, n)) || (total < INFINITY && total > scan)) seeds.count = 0;
    else if (total == INFINITY && !damaged) {
        /* Perhaps only some are slow, long ones or short ones. But a scan for these takes nearly as long as
         * one for all, unless there are very many. */
        total = list_queries(g, q, n, o->k, scan / (double)n, false, &seeds, found, &left_out, &damaged);
        if (left_out && seeds.count && total + rest_time(g, q, n, o->k, found, choose_scan) > scan) seeds.count = 0;
        places = damaged ? 0 : count_places(&g->index, &seeds);
    }
    if (!seeds.count) memset(found, 0, (size_t)n * sizeof *found);
    trace("index: %lld words, %.0f places, %.3f ms expected, scan %.3f ms", (long long)seeds.count, places, total / 1e6, scan / 1e6);
    if (!damaged && seeds.count) {
        Lookup l = {.g = g, .seeds = &seeds, .check = xmalloc((size_t)o->threads * sizeof *l.check)};
        atomic_init(&l.damaged, false);
        for (int i = 0; i < o->threads; i++) {
            checker_init(&l.check[i], g, q, n, o->k, &seeds);
            checker_begin(&l.check[i], 0, g->letters);
            l.check[i].doubt = true;
        }
        /* Reading ahead (128 KB at a time) only pays off when most of the file gets touched. */
        genome_expect(g, g->map && places < (double)(g->map->size >> 17));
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
    seeds_free(&seeds);
    for (int64_t i = 0; damaged && i < n; i++) found[i] = false;
    return !damaged;
}
