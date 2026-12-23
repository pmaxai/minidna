/* The scan method "seeds": lists the seeds (seeds.h) of all queries, looks up
 * the words of the genome in one pass, and checks the queries that a word
 * belongs to right there. One pass serves all queries, so many patterns cost
 * little more than one. */
#include "buckets.h"
#include "check.h"
#include "ranks.h"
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

static double word_count(int letters) { return (double)(1ull << 2 * letters); }

/* For looking at one position; `delay`: see word_filter_delay. */
static double per_position(int letters, int step, double words, int cpu, double delay) {
    if (use_pairs(letters, step)) { /* one load for two positions */
        static const double base[CPU_LEVELS] = {1.1, 1.1, .24, .2, .2}, more[CPU_LEVELS] = {.05, .05, .025, .045, .045};
        double larger = fmax(0, log2((double)pair_table_size(letters, step) / 65536)), share = words / (double)(1ull << 2 * letters);
        return base[cpu] + more[cpu] * larger + (cpu == 2 ? fmin(.2, 30 * share) : 0) + delay / 2;
    }
    static const double base[CPU_LEVELS] = {1.75, 1.75, .47, .37, .36}, more[CPU_LEVELS] = {.025, .025, .012, .011, .008};
    double size = words > 5000 ? .12 * log2(words / 5000) : 0; /* the table leaves the first cache */
    /* a table with a bit for every word (make_table) grows no further */
    double most = letters <= RANKS_MOST_LETTERS ? word_count(letters) / 32 : INFINITY;
    if (words > SECOND_CACHE) size += log2(fmax(fmin(words, most) / SECOND_CACHE, 1));
    if (cpu >= 2 && step > 16) size += .35; /* letters loaded one by one */
    return base[cpu] + size + more[cpu] * step + delay;
}

/* The words of all seeds. */
typedef struct {
    bool ranked; /* which of the next two is used */
    Buckets buckets;
    Ranks ranks;
    uint32_t *bits; /* one of these two, the other is NULL; perhaps those of `ranks` */
    void *pairs;
    uint32_t factor; /* this and the shifts: as in WordFilter */
    int shift, shift_second;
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
            if (each > SECOND_CACHE)
                time += positions * words / word_count(letters) * (letters <= RANKS_MOST_LETTERS ? 1 : 5) * log2(each / SECOND_CACHE);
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
    Table t = {.ranked = ranks_fit(s->count, letters), .factor = WORD_HASH, .shift = 32 - bits, .shift_second = 27 - bits};
    if (t.ranked) t.ranks = ranks_make(s->s, s->count, letters);
    else t.buckets = buckets_make(s->s, s->count, bits > 12 + 4 ? bits - 4 : 12);
    double count = (double)s->count, marked = 1 - exp(-2 * count / (double)(1ll << bits)); /* share of the bits */
    t.often = marked * marked + count / word_count(letters) > .01;
    if (use_pairs(letters, step)) {
        t.pairs = xcalloc(1, pair_table_size(letters, step) + 4);
        t.often = count / word_count(letters) > .01;
        for (int64_t i = 0; i < s->count; i++) pair_mark(t.pairs, s->s[i].word, letters, step);
        return t;
    }
    if (t.ranked && 2 * letters <= bits + 1) { /* the bits that are there anyway, and no false hits */
        t.bits = t.ranks.bits;
        t.factor = 1, t.shift = t.shift_second = 0;
        t.often = count / word_count(letters) > .01;
        return t;
    }
    t.bits = xcalloc((size_t)1 << (bits - 5), 4);
    for (int64_t i = 0; i < s->count; i++) t.bits[(s->s[i].word * WORD_HASH >> t.shift) / 32] |= word_bits(s->s[i].word, t.shift);
    return t;
}

static void free_table(Table *t) {
    if (!t->ranked || t->bits != t->ranks.bits) xfree(t->bits);
    xfree(t->pairs);
    if (t->ranked) ranks_free(&t->ranks);
    else buckets_free(&t->buckets);
}

static void look_up(const Table *t, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n) {
    if (t->ranked) ranks_look_up(&t->ranks, check, packed, from, place, n);
    else buckets_look_up(&t->buckets, check, packed, from, place, n);
}

/* --- scanning ------------------------------------------------------------- */
static void do_chunk(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    Checker *check = &c->check[worker];
    const uint8_t *packed = c->g->packed;
    int step = c->shape.step;
    uint32_t found[BLOCK + 16];
    int64_t from = task * c->chunk * step, end = min64(from + c->chunk * step, c->g->letters);
    const Table *t = &c->table;
    WordFilter f = {packed, c->shape.letters, step, t->bits, t->factor, t->shift, t->shift_second, t->pairs, t->often};
    checker_begin(check, from, end);
    while (from < end) {
        int64_t count = min64((end - from) / step / 64 * 64, BLOCK);
        if (count) {
            int64_t n = c->filter(&f, from, count, found);
            look_up(&c->table, check, packed, from, found, n);
            from += count * step;
        } else { /* the last few: the filter would read too far */
            look_up(&c->table, check, packed, from, &(uint32_t){0}, 1);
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
    trace("table for the words");
    int64_t each = c.chunk * shape.step;
    run_tasks(o->threads, (g->letters + each - 1) / each, do_chunk, &c);
    trace("scanned");
    checkers_finish(c.check, o->threads, windows);
    xfree(c.check);
    free_table(&c.table);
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
