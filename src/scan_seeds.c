/* The scan method "seeds": lists the seeds (seeds.h) of all queries, looks up
 * the words of the genome in one pass, and checks the queries that a word
 * belongs to right there. One pass serves all queries, so many patterns cost
 * little more than one. */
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
    BLOCK = 1 << 12,       /* positions filtered at once */
    MIN_LETTERS = 6,
    MIN_BITS = 13, MAX_BITS = 24,
};

/* Nanoseconds, measured on one processor with tools/words.sh; only their
 * proportions matter. The arrays go by cpu_level(). */
static const double PER_WORD = 60;
static const double FIXED = 30000; /* choosing, and the tables: a short genome is done before that */
static const double PER_CANDIDATE[4] = {90, 90, 60, 45};
static double per_position(int step, double words, int cpu) {
    static const double base[4] = {1.7, 1.7, 1, .62};
    double fresh = cpu >= 3 && step >= 4 ? .25 : 0; /* every position needs its own load */
    double size = words > 5000 ? .5 * log2(words / 5000) : 0; /* the table leaves the first cache */
    return base[cpu] + fresh + size + .03 * step;
}

typedef struct {
    int letters, step;
} Shape;

/* The seeds sorted by hash. */
typedef struct {
    Seed *seed;
    uint32_t *first; /* seeds with the hash h: first[h >> down] .. first[(h >> down) + 1], and a few others */
    int down;
    uint32_t *bits;
    int shift; /* as in WordFilter */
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
    const char *given = getenv("MINIDNA_WORDS");
    Shape s;
    if (!given || sscanf(given, "%d,%d", &s.letters, &s.step) != 2) return false;
    if (s.letters < 1 || (s.step != 1 && s.step != 2 && (s.step < 4 || s.step > 64 || s.step % 4)) || s.letters > most_letters(s.step))
        return false;
    *shape = s;
    return true;
}

static Shape choose_shape(const Genome *g, const Query *q, int64_t n, int64_t k, int cpu, double *expected) {
    enum { SAMPLE = 64 };
    Shape best = {0};
    double best_time = 0;
    int64_t sample = min64(n, SAMPLE);
    for (int64_t i = 0; i < sample; i++) best_time += scan_lanes_time(g, &q[i * n / sample], k);
    *expected = best_time * (double)n / (double)sample;
    if (*expected < FIXED) return best;
    best_time -= FIXED * (double)sample / (double)n;
    for (size_t s = 0; s < sizeof steps / sizeof *steps; s++) {
        double positions = (double)g->letters / steps[s];
        SeedCosts c = {PER_WORD, PER_CANDIDATE[cpu], positions};
        for (int letters = MIN_LETTERS; letters <= most_letters(steps[s]); letters++) {
            double time = 0, cost = 0, words = 0;
            Cut cut = {0};
            const Query *before = NULL;
            for (int64_t i = 0; i < sample && time < best_time; i++) {
                const Query *now = &q[i * n / sample];
                double other = scan_lanes_time(g, now, k);
                if (!before || before->m != now->m || !before->plain || !now->plain)
                    cut = seeds_cut(now, k, letters, steps[s], &c, &cost);
                before = now;
                if (cost < other) time += cost, words += cut.words;
                else time += other;
            }
            double share = (double)sample / (double)n; /* one pass serves all queries */
            time += positions * per_position(steps[s], words / share, cpu) * share;
            if (time < best_time) best_time = time, best = (Shape){letters, steps[s]};
        }
    }
    if (best.step) *expected = best_time * (double)n / (double)sample + FIXED;
    return best;
}

double scan_seeds_time(const Genome *g, const Query *q, int64_t n, int64_t k) {
    double time;
    choose_shape(g, q, n, k, cpu_level(), &time);
    return time;
}

/* --- the table ------------------------------------------------------------ */
static uint32_t hash(const Table *t, uint32_t word) { return word * WORD_HASH >> t->shift; }

static Table make_table(Seeds *s) {
    Table t = {0};
    int bits = MIN_BITS;
    while (bits < MAX_BITS && s->count << 5 > 1ll << bits) bits++;
    t.shift = 32 - bits;
    int buckets = bits > 12 + 4 ? bits - 4 : 12;
    t.down = bits - buckets;
    t.bits = xcalloc((size_t)1 << (bits - 5), 4);
    t.first = xcalloc(((size_t)1 << buckets) + 2, sizeof *t.first);
    t.seed = xmalloc((size_t)s->count * sizeof *t.seed);
    uint32_t *next = t.first + 2; /* counting sort: next[b] becomes first[b + 1] */
    for (int64_t i = 0; i < s->count; i++) next[hash(&t, s->s[i].word) >> t.down]++;
    for (int64_t b = 1; b < 1ll << buckets; b++) next[b] += next[b - 1];
    next = t.first + 1;
    for (int64_t i = 0; i < s->count; i++) {
        uint32_t h = hash(&t, s->s[i].word);
        t.bits[h / 32] |= 1u << (h % 32);
        t.seed[next[h >> t.down]++] = s->s[i];
    }
    return t;
}

/* --- scanning ------------------------------------------------------------- */
static void look_up(const Table *t, Checker *check, uint32_t word, int64_t pos) {
    uint32_t b = hash(t, word) >> t->down;
    for (uint32_t i = t->first[b]; i < t->first[b + 1]; i++)
        if (t->seed[i].word == word) checker_add(check, &t->seed[i], pos);
}

static void do_chunk(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    Checker *check = &c->check[worker];
    const uint8_t *packed = c->g->packed;
    int step = c->shape.step;
    uint32_t found[BLOCK + 16], mask = word_mask(c->shape.letters);
    int64_t from = task * c->chunk * step, end = min64(from + c->chunk * step, c->g->letters);
    WordFilter f = {packed, c->shape.letters, step, c->table.bits, c->table.shift};
    checker_begin(check, from, end);
    while (from < end) {
        int64_t count = min64((end - from) / step / 64 * 64, BLOCK);
        if (count) {
            int64_t n = c->filter(&f, from, count, found);
            for (int64_t i = 0; i < n; i++)
                look_up(&c->table, check, (uint32_t)genome_letters32(packed, from + found[i]) & mask, from + found[i]);
            from += count * step;
        } else { /* the last few: the filter would read too far */
            look_up(&c->table, check, (uint32_t)genome_letters32(packed, from) & mask, from);
            from += step;
        }
    }
    checker_flush(check);
}

/* --- all together --------------------------------------------------------- */
/* One pass over the genome for all seeds. */
static void look_for(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Shape shape, Seeds *seeds,
                     Windows *windows) {
    Scan c = {.g = g, .shape = shape, .table = make_table(seeds), .filter = word_filter(cpu_level())};
    int64_t chunk = o->piece ? o->piece : CHUNK;
    c.chunk = (chunk / shape.step / 64 + 1) * 64;
    c.check = xmalloc((size_t)o->threads * sizeof *c.check);
    for (int i = 0; i < o->threads; i++) checker_init(&c.check[i], g, q, n, o->k);
    trace("table with %d bits", 32 - c.table.shift);
    int64_t each = c.chunk * shape.step;
    run_tasks(o->threads, (g->letters + each - 1) / each, do_chunk, &c);
    trace("scanned");
    checkers_finish(c.check, o->threads, windows);
    xfree(c.check);
    xfree(c.table.bits), xfree(c.table.first), xfree(c.table.seed);
}

void scan_seeds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    int cpu = cpu_level();
    double time;
    Shape shape = choose_shape(g, q, n, o->k, cpu, &time);
    bool given = shape_given(&shape);
    Seeds seeds = {0};
    SeedCosts costs = {PER_WORD, PER_CANDIDATE[cpu], (double)g->letters / max64(shape.step, 1)};
    trace("chose words of %d letters at every %d. position, %.3f ms expected", shape.letters, shape.step, time / 1e6);
    int64_t rest = 0; /* queries that are faster without seeds */
    for (int64_t i = 0; i < n; i++) {
        double cost = INFINITY;
        Cut cut = {0};
        if (shape.step) cut = seeds_cut(&q[i], o->k, shape.letters, shape.step, &costs, &cost);
        if (cut.parts && (given || cost < scan_lanes_time(g, &q[i], o->k))) {
            seeds_list(&seeds, &q[i], (uint32_t)i, o->k, cut, shape.letters, shape.step);
        } else {
            scan_lanes(g, &q[i], 1, o, &windows[i]);
            rest++;
        }
    }
    trace("%lld seeds, %lld queries scanned without", (long long)seeds.count, (long long)rest);
    if (seeds.count) look_for(g, q, n, o, shape, &seeds, windows);
    xfree(seeds.s);
}
