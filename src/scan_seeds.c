/* The scan method "seeds": lists the seeds (seeds.h) of all queries, looks up
 * the words of the genome in one pass, and checks the queries that a word
 * belongs to right there. One pass serves all queries, so many patterns cost
 * little more than one. */
#include "buckets.h"
#include "check.h"
#include "scan.h"
#include "util.h"
#include "word_filter.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    CHUNK = 1 << 21,       /* letters per task */
    BLOCK = BUCKETS_MOST_PLACES, /* positions filtered at once */
    MIN_LETTERS = 6,
    MIN_BITS = 13, LARGE_BITS = 23, MAX_BITS = 24,
};

/* Nanoseconds, measured on one processor with tools/words.sh; only their
 * proportions matter. The arrays go by cpu_level(). */
static const double PER_WORD = 55;
static const double FIXED = 30000; /* choosing, and the tables: a short genome is done before that */
static const double PER_PLACE[CPU_LEVELS] = {54, 54, 36, 27, 23}, PER_COMPARE[CPU_LEVELS] = {36, 36, 24, 18, 15};
static const double SECOND_CACHE = 130000; /* with more words the table and the seeds don't fit in there */
/* More words are looked for in several passes: otherwise memory is too slow for them. */
static const double MOST_WORDS = 1500000;
static double passes_for(double words) { return ceil(fmax(words, 1) / MOST_WORDS); }
/* Larger tables of pairs don't fit into the second cache. */
static bool use_pairs(int letters, int step) { return step <= 2 && letters >= step && pair_table_size(letters, step) <= 1 << 20; }

/* For looking at one position; `delay`: see word_filter_delay. */
static double per_position(int letters, int step, double words, int cpu, double delay) {
    if (use_pairs(letters, step)) { /* one load for two positions */
        static const double base[CPU_LEVELS] = {1.1, 1.1, .24, .2, .2}, more[CPU_LEVELS] = {.05, .05, .025, .045, .045};
        double larger = fmax(0, log2((double)pair_table_size(letters, step) / 65536)), share = words / (double)(1ull << 2 * letters);
        return base[cpu] + more[cpu] * larger + (cpu == 2 ? fmin(.2, 30 * share) : 0) + delay / 2;
    }
    static const double base[CPU_LEVELS] = {1.75, 1.75, .47, .37, .36}, more[CPU_LEVELS] = {.025, .025, .012, .011, .008};
    double size = words > 5000 ? .12 * log2(words / 5000) : 0; /* the table leaves the first cache */
    if (words > SECOND_CACHE) size += log2(words / SECOND_CACHE);
    if (cpu >= 2 && step > 16) size += .35; /* letters loaded one by one */
    return base[cpu] + size + more[cpu] * step + delay;
}

/* The words of all seeds. */
typedef struct {
    Buckets buckets;
    uint32_t *bits; /* one of these two, the other is NULL */
    void *pairs;
    int shift;  /* as in WordFilter */
    bool often; /* the same */
} Table;

typedef struct {
    const Genome *g;
    Shape shape;
    Table table;
    WordFilterFn filter;
    int64_t chunk; /* positions per task */
    Checker *check; /* one per thread */
} Scan;

/* --- choosing ------------------------------------------------------------- */
static const int steps[] = {1, 2, 4, 8, 12, 16, 20, 24, 32, 48, 64};
static int most_letters(int step) { return step == 1 ? 13 : step == 2 ? 14 : 16; } /* see word_filter.h */

/* For tests and measurements: MINIDNA_WORDS=LETTERS,STEP */
static bool shape_given(Shape *shape) {
    const char *given = setting("MINIDNA_WORDS");
    Shape s = {0};
    if (!given || sscanf(given, "%d,%d", &s.letters, &s.step) != 2) return false;
    if (s.letters < 1 || (s.step != 1 && s.step != 2 && (s.step < 4 || s.step > 64 || s.step % 4)) || s.letters > most_letters(s.step))
        return false;
    *shape = s;
    return true;
}

static double word_count(int letters) { return (double)(1ull << 2 * letters); }

/* The fastest shape for these queries, and its time; step 0: none is faster
 * than scan_lanes for all of them, or than `limit`. */
static Shape choose_shape(const Genome *g, const Query *q, int64_t n, int64_t k, int cpu, double limit, double *expected) {
    enum { SAMPLE = 64 };
    Shape best = {0};
    double best_time = 0, other[SAMPLE]; /* other: with scan_lanes */
    int64_t sample = min64(n, SAMPLE);
    const Query *use[SAMPLE];
    for (int64_t i = 0; i < sample; i++) use[i] = &q[i * n / sample], best_time += other[i] = scan_lanes_time(g, use[i], k);
    double share = (double)sample / (double)n; /* one pass serves all queries */
    *expected = best_time / share;
    if (*expected < FIXED) return best;
    best_time = fmin(best_time, limit * share) - FIXED * share;
    double delay = word_filter_delay(cpu);
    for (size_t s = 0; s < sizeof steps / sizeof *steps; s++) {
        double positions = (double)g->letters / steps[s];
        SeedCosts c = {PER_WORD, PER_PLACE[cpu], PER_COMPARE[cpu], positions, true};
        /* a part with e errors makes at least e + 1 words per offset, however long they are */
        double fewest = 0;
        for (int64_t i = 0; i < sample; i++) fewest += fmin(other[i], (double)((k + 1) * steps[s]) * PER_WORD);
        for (int letters = MIN_LETTERS; letters <= most_letters(steps[s]); letters++) {
            double least = positions * per_position(letters, steps[s], 0, cpu, delay) * share, time = least, cost = 0, words = 0;
            if (least + fewest >= best_time) continue;
            Cut cut = {0};
            for (int64_t i = 0; i < sample && time < best_time; i++) {
                if (!i || !seeds_alike(use[i], use[i - 1]))
                    cut = seeds_cut(use[i], k, (Shape){letters, steps[s], false}, &c, fmin(other[i], best_time - time), &cost);
                if (cut.parts) time += cost, words += cut.words;
                else time += other[i];
            }
            double passes = passes_for(words / share), each = words / share / passes;
            time += positions * per_position(letters, steps[s], each, cpu, delay) * passes * share - least;
            if (use_pairs(letters, steps[s])) time += .1 * (double)pair_table_size(letters, steps[s]) * passes * share; /* emptying the table */
            /* the seed of a candidate then has to be loaded first */
            if (each > SECOND_CACHE) time += positions * words / word_count(letters) * 5 * log2(each / SECOND_CACHE);
            if (time < best_time) best_time = time, best = (Shape){letters, steps[s], false};
        }
    }
    if (best.step) *expected = best_time / share + FIXED;
    return best;
}

double scan_seeds_time(const Genome *g, const Query *q, int64_t n, int64_t k, double limit, Shape *shape) {
    double time;
    *shape = choose_shape(g, q, n, k, cpu_level(), limit, &time);
    return time;
}

/* --- the table ------------------------------------------------------------ */
static Table make_table(const Seeds *s, int letters, int step) {
    int bits = MIN_BITS; /* 32 per word, but only 16 where the table is larger than half of the second cache */
    while (bits < MAX_BITS && s->count << (bits < LARGE_BITS ? 5 : 4) > 1ll << bits) bits++;
    Table t = {buckets_make(s->s, s->count, bits > 12 + 4 ? bits - 4 : 12), NULL, NULL, 32 - bits, false};
    double count = (double)s->count, marked = 1 - exp(-2 * count / (double)(1ll << bits)); /* share of the bits */
    t.often = marked * marked + count / word_count(letters) > .01;
    if (use_pairs(letters, step)) {
        t.pairs = xcalloc(1, pair_table_size(letters, step) + 4);
        t.often = count / word_count(letters) > .01;
        for (int64_t i = 0; i < s->count; i++) pair_mark(t.pairs, s->s[i].word, letters, step);
        return t;
    }
    t.bits = xcalloc((size_t)1 << (bits - 5), 4);
    for (int64_t i = 0; i < s->count; i++) t.bits[(s->s[i].word * WORD_HASH >> t.shift) / 32] |= word_bits(s->s[i].word, t.shift);
    return t;
}

/* --- scanning ------------------------------------------------------------- */
static void do_chunk(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    Checker *check = &c->check[worker];
    const uint8_t *packed = c->g->packed;
    int step = c->shape.step;
    uint32_t found[BLOCK + 16];
    int64_t from = task * c->chunk * step, end = min64(from + c->chunk * step, c->g->letters);
    WordFilter f = {packed, c->shape.letters, step, c->table.bits, c->table.shift, c->table.pairs, c->table.often};
    checker_begin(check, from, end);
    while (from < end) {
        int64_t count = min64((end - from) / step / 64 * 64, BLOCK);
        if (count) {
            int64_t n = c->filter(&f, from, count, found);
            buckets_look_up(&c->table.buckets, check, packed, from, found, n);
            from += count * step;
        } else { /* the last few: the filter would read too far */
            buckets_look_up(&c->table.buckets, check, packed, from, &(uint32_t){0}, 1);
            from += step;
        }
    }
    checker_flush(check);
}

/* --- all together --------------------------------------------------------- */
/* One pass over the genome for all seeds. */
static void look_for(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Shape shape, Seeds *seeds,
                     Windows *windows) {
    Scan c = {.g = g, .shape = shape, .table = make_table(seeds, shape.letters, shape.step)};
    c.filter = word_filter(cpu_level(), c.table.pairs);
    int64_t chunk = o->piece ? o->piece : CHUNK;
    c.chunk = (chunk / shape.step / 64 + 1) * 64;
    c.check = xmalloc((size_t)o->threads * sizeof *c.check);
    for (int i = 0; i < o->threads; i++) checker_init(&c.check[i], g, q, n, o->k, seeds);
    trace("table with %d bits", 32 - c.table.shift);
    int64_t each = c.chunk * shape.step;
    run_tasks(o->threads, (g->letters + each - 1) / each, do_chunk, &c);
    trace("scanned");
    checkers_finish(c.check, o->threads, windows);
    xfree(c.check);
    xfree(c.table.bits), xfree(c.table.pairs);
    buckets_free(&c.table.buckets);
}

void scan_seeds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    int cpu = cpu_level();
    double time = 0;
    Shape shape = {o->words.letters, o->words.step, false};
    if (!o->words.known) shape = choose_shape(g, q, n, o->k, cpu, INFINITY, &time);
    bool given = shape_given(&shape);
    Seeds seeds = {0};
    SeedCosts costs = {PER_WORD, PER_PLACE[cpu], PER_COMPARE[cpu], (double)g->letters / (double)max64(shape.step, 1), false};
    trace("words of %d letters at every %d. position", shape.letters, shape.step);
    Cut *cut = xcalloc((size_t)n, sizeof *cut);
    int64_t rest = 0; /* queries that are faster without seeds */
    double words = 0;
    for (int64_t i = 0; i < n; i++) {
        double cost;
        if (i && seeds_alike(&q[i], &q[i - 1])) cut[i] = cut[i - 1];
        else if (shape.step) cut[i] = seeds_cut(&q[i], o->k, shape, &costs, given ? INFINITY : scan_lanes_time(g, &q[i], o->k), &cost);
        words += cut[i].words;
        if (!cut[i].parts) scan_lanes(g, &q[i], 1, o, &windows[i]), rest++;
    }
    double passes = passes_for(words), each = words / passes; /* per pass */
    trace("%.0f words in passes of %.0f, %lld queries scanned without", words, each, (long long)rest);
    words = 0; /* in this pass */
    for (int64_t i = 0; i < n; i++) {
        if (cut[i].parts) seeds_list(&seeds, &q[i], (uint32_t)i, o->k, cut[i], shape);
        words += cut[i].words;
        /* the last pass takes everything that is left: a few words more cost less than one more pass */
        if (!seeds.count || (i + 1 < n && (passes <= 1 || words < each))) continue;
        words = 0, passes--;
        trace("%lld seeds", (long long)seeds.count);
        look_for(g, q, n, o, shape, &seeds, windows);
        seeds_free(&seeds);
    }
    xfree(cut);
}
