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

/* The first of the rising numbers pos[a] .. pos[b - 1] that is at least `least`, or b.
 * *damaged is set if the last few looked at do not rise. */
static uint32_t first_from(const uint32_t *pos, uint32_t a, uint32_t b, uint64_t least, bool *damaged) {
    enum { FEW_NUMBERS = 16 };
    while (b - a > FEW_NUMBERS) {
        uint32_t middle = a + (b - a) / 2;
        if (pos[middle] < least) a = middle + 1;
        else b = middle;
    }
    uint32_t below = 0, falling = 0;
    for (uint32_t i = a; i < b; i++) below += pos[i] < least;
    for (uint32_t i = a + 1; i < b; i++) falling |= pos[i] <= pos[i - 1];
    *damaged |= falling;
    return a + below;
}

/* The part of `pos` for the letters of a word that are in the table; false if the file is damaged. */
static bool find_word(const Index *x, uint32_t word, int letters, uint32_t *a, uint32_t *b) {
    uint64_t w = genome_word_first_high(word, letters);
    int more = 2 * (x->letters - letters);
    *a = x->first[more >= 0 ? w << more : w >> -more];
    *b = x->first[more >= 0 ? (w + 1) << more : (w >> -more) + 1];
    return *a <= *b && *b <= x->count;
}

/* Leaves of that part the numbers with the word's other letters, which stand in them. */
static void narrow(const Index *x, uint32_t word, int letters, uint32_t *a, uint32_t *b, bool *damaged) {
    int more = 2 * (letters - x->letters);
    if (more <= 0) return;
    uint64_t behind = genome_word_first_high(word, letters) & ((1u << more) - 1);
    uint32_t to = *b;
    *a = first_from(x->pos, *a, to, behind << (32 - more), damaged);
    *b = first_from(x->pos, *a, to, (behind + 1) << (32 - more), damaged);
}

/* About how many places a word leads to. Only where there are many, which are often copies of each other, they are counted. */
static double about_places(const Index *x, uint32_t word, int letters, uint32_t a, uint32_t b, bool *damaged) {
    enum { MANY = 64 };
    if (letters <= x->letters) return b - a;
    if (b - a <= MANY) return (double)(b - a) / (double)(1 << 2 * (letters - x->letters));
    narrow(x, word, letters, &a, &b, damaged);
    return b - a;
}

static bool readable(const Genome *g, uint32_t i) { return (int64_t)index_number(&g->index, i) * g->index.step < g->letters; }

/* The first letters of the word at the position pos[i], comparable by size. */
static uint32_t word_of(const Genome *g, uint32_t i, int letters) {
    return genome_word_first_high((uint32_t)genome_letters29(g->packed, (int64_t)index_number(&g->index, i) * g->index.step), letters);
}

/* What find_word gives, and what narrow leaves of it. */
typedef struct {
    uint32_t from, to, a, b;
} Range;

/* Whether pos[i], which belongs to the letters `word` of the table, says the truth about them and those behind them. */
static bool honest(const Genome *g, uint32_t i, uint32_t word) {
    const Index *x = &g->index;
    return readable(g, i) && word_of(g, i, x->letters + x->more) == (word << 2 * x->more | (uint32_t)((uint64_t)x->pos[i] >> (32 - 2 * x->more)));
}

/* The positions are sorted by their words. So if those next to the ones of a
 * word belong to a smaller and to a larger word, none is missing. (Those of the
 * word itself are compared by the checker.) If one next to them has the same
 * letters in the table, only what stands in its number has put it there: then
 * this has to be right, or it may be one of those that are wanted. */
static bool complete(const Genome *g, const Seed *s, const Range *r) {
    const int letters = s->ref.letters, behind = letters - g->index.letters;
    const uint32_t word = genome_word_first_high(s->word, letters);
    if (r->a > r->from) {
        if (!honest(g, r->a - 1, word >> 2 * behind)) return false;
    } else if (r->a > 0 && !(readable(g, r->a - 1) && word_of(g, r->a - 1, letters) < word)) return false;
    if (r->b < r->to) return honest(g, r->b, word >> 2 * behind);
    return r->b == g->index.count || (readable(g, r->b) && word_of(g, r->b, letters) > word);
}

static void do_group(void *ctx, int64_t task, int worker) {
    Lookup *l = ctx;
    const Index *x = &l->g->index;
    Checker *check = &l->check[worker];
    const Seed *s = l->seeds->s + task * GROUP;
    int n = (int)min64(GROUP, l->seeds->count - task * GROUP);
    Range r[GROUP];
    for (int i = 0; i < n; i++) {
        if (!find_word(x, s[i].word, s[i].ref.letters, &r[i].from, &r[i].to)) {
            atomic_store(&l->damaged, true);
            return;
        }
        __builtin_prefetch(x->pos + r[i].from);
        __builtin_prefetch(x->pos + r[i].to);
    }
    bool wrong = false;
    for (int i = 0; i < n; i++) {
        r[i].a = r[i].from, r[i].b = r[i].to;
        narrow(x, s[i].word, s[i].ref.letters, &r[i].a, &r[i].b, &wrong);
    }
    for (int i = 0; i < n; i++) {
        const uint32_t a = r[i].a, b = r[i].b;
        if (a > 0 && readable(l->g, a - 1)) __builtin_prefetch(l->g->packed + (int64_t)index_number(x, a - 1) * x->step / 4);
        if (b < x->count && readable(l->g, b)) __builtin_prefetch(l->g->packed + (int64_t)index_number(x, b) * x->step / 4);
    }
    for (int i = 0; i < n; i++)
        if (wrong || !complete(l->g, &s[i], &r[i])) {
            atomic_store(&l->damaged, true);
            return;
        }
    for (int i = 0; i < n; i++) {
        int64_t before = l->seeds->part[s[i].ref.part].start + s[i].ref.offset + check->k; /* where the letters begin that will be needed */
        for (uint32_t j = r[i].a; j < r[i].b; j++) {
            int64_t pos = (int64_t)index_number(x, j) * x->step;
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
static const double SURELY = 1.2, WORTH = 50000 /* ns, for choosing another cut */;

/* How to cut a query, for words of which length, and the time expected for it (infinite if it reaches `limit`). */
typedef struct {
    const Query *q; /* what for; queries like it have the same one */
    Cut cut;
    Shape shape;
    double time;
} Choice;

/* Tries words of so many letters; whether they are better. */
static bool try_letters(const Index *x, const Query *q, int64_t k, const SeedCosts *costs, int letters, Choice *best) {
    double time, places = costs->positions / exp2(2 * letters);
    Shape shape = {.letters = letters, .step = x->step, .open = true, .place = places * costs->per_place / PER_WORD};
    Cut cut = seeds_cut(q, k, shape, costs, best->time, &time);
    if (cut.parts) *best = (Choice){q, cut, shape, time};
    return cut.parts;
}

/* Words can be as long as the table's, or have some of the letters behind those as well. Two more are usually
 * best: then a word has less than one place by chance. From there on the others are tried while they get better,
 * because for short genomes choosing takes longer than looking up.
 * With letters like N the strands differ, so the last two choices are remembered. */
static Choice choose_cut(const Index *x, const Query *q, int64_t k, const SeedCosts *costs, double limit, Choice last[2]) {
    for (int i = 0; i < 2; i++)
        if (last[i].q && seeds_alike(last[i].q, q)) return last[i];
    Choice best = {.q = q, .time = limit};
    const int least = x->letters, most = least + x->more, first = least + (int)min64(x->more, 2);
    if (!try_letters(x, q, k, costs, first, &best)) {
        if (first > least) try_letters(x, q, k, costs, first - 1, &best);
    } else if (best.cut.parts > k) { /* no errors in any part: then longer words are never more */
        if (first < most) try_letters(x, q, k, costs, most, &best);
    } else {
        for (int l = first - 1; l >= least && try_letters(x, q, k, costs, l, &best); l--) {}
        for (int l = first + 1; l <= most && best.shape.letters == l - 1 && try_letters(x, q, k, costs, l, &best); l++) {}
    }
    if (!best.cut.parts) best.time = INFINITY;
    last[1] = last[0];
    return last[0] = best;
}

/* Lists the words of a cut. Returns the time for looking them up, *places gets what checking the places takes of it. */
static double list_cut(const Genome *g, const Query *q, uint32_t number, int64_t k, const Choice *choice, double per_place, Seeds *seeds, double *places,
                       bool *damaged) {
    const Index *x = &g->index;
    const int64_t before = seeds->count;
    seeds_list(seeds, NULL, q, number, k, choice->cut, choice->shape);
    *places = 0;
    for (int64_t i = before; i < seeds->count; i++) {
        const Seed s = seeds->s[i];
        uint32_t a, b;
        if (!find_word(x, s.word, s.ref.letters, &a, &b)) *damaged = true;
        /* where an exact part has further letters, hardly any place needs the real check */
        else *places += about_places(x, s.word, s.ref.letters, a, b, damaged) * (seeds->part[s.ref.part].exact ? per_place * .8 : choice->cut.check);
    }
    return *places + PER_WORD * (double)(seeds->count - before);
}

/* Lists the words of a query if looking them up takes less than `limit` ns (and by
 * estimate less than `share`), and returns that time. *estimate gets the time expected before listing them, which may be
 * infinite if it is more than `share`, unless `exactly` is set: cutting is faster with a limit.
 *
 * The limit is the time of a scan, which is estimated as if the genome were
 * random. In a real one, repeats make more places, and the index knows them
 * all; but a scan would have to check them, too, though faster, because it
 * meets them in order. So half of what goes beyond the estimate counts. */
static double list_words(const Genome *g, const Query *q, uint32_t number, int64_t k, double limit, double share, bool exactly, Choice last[2], Seeds *seeds,
                         double *estimate, bool *damaged) {
    const Index *x = &g->index;
    const int64_t before = seeds->count, parts = seeds->parts;
    /* Open words hold at least one letter of their part without an error, so they
     * never stand where there is only N, which the index leaves out. */
    SeedCosts costs = {.per_word = PER_WORD, .per_place = per_place(g), .per_compare = PER_COMPARE[cpu_level()], .positions = (double)x->count};
    Choice choice = choose_cut(x, q, k, &costs, exactly ? INFINITY : share * SURELY, last);
    *estimate = choice.time;
    if (!choice.cut.parts || choice.cut.words * PER_WORD > limit || *estimate > share * SURELY) return INFINITY;
    double at_places, time = list_cut(g, q, number, k, &choice, costs.per_place, seeds, &at_places, damaged);
    /* In repeats short words stand at more places than by chance. Then longer ones
     * may be better, although there are more of them; unless the parts fill words of the greatest length already. */
    const double expected = choice.time - choice.cut.words * PER_WORD;
    const bool filled = q->m >= choice.cut.parts * (x->letters + x->more + x->step);
    if (x->more && !filled && expected > 0 && at_places > WORTH && at_places > 1.5 * expected) {
        costs.positions *= at_places / expected;
        Choice none[2] = {0}, other = choose_cut(x, q, k, &costs, time * .85, none);
        if (other.cut.parts) {
            seeds->count = before, seeds->parts = parts;
            time = list_cut(g, q, number, k, &other, costs.per_place, seeds, &at_places, damaged);
        }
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
    Choice last[2] = {0};
    seeds->count = *left_out = 0;
    for (int64_t i = 0; i < n && !*damaged; i++) {
        double estimate, time = list_words(g, &q[i], (uint32_t)i, k, limit, share, all && n >= SAMPLE, last, seeds, &estimate, damaged);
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

/* About how many places the words lead to. */
static double count_places(const Index *x, const Seeds *s, bool *damaged) {
    double n = 0;
    uint32_t a, b;
    for (int64_t i = 0; i < s->count; i++)
        if (find_word(x, s->s[i].word, s->s[i].ref.letters, &a, &b)) n += about_places(x, s->s[i].word, s->s[i].ref.letters, a, b, damaged);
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
        places = damaged || total == INFINITY ? 0 : count_places(&g->index, &seeds, &damaged);
        total += mapping_time(g, (double)seeds.count, places);
    } else if (!damaged) places = count_places(&g->index, &seeds, &damaged);
    if (left_out == n || (total == INFINITY && all_alike(q, n)) || (total < INFINITY && total > scan)) seeds.count = 0;
    else if (total == INFINITY && !damaged) {
        /* Perhaps only some are slow, long ones or short ones. But a scan for these takes nearly as long as
         * one for all, unless there are very many. */
        total = list_queries(g, q, n, o->k, scan / (double)n, false, &seeds, found, &left_out, &damaged);
        if (left_out && seeds.count && total + rest_time(g, q, n, o->k, found, choose_scan) > scan) seeds.count = 0;
        places = damaged ? 0 : count_places(&g->index, &seeds, &damaged);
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
