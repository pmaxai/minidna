/* The scan method "seeds": lists the seeds (seeds.h) of all queries, looks up
 * the words of the genome in one pass, and checks the queries that a word
 * belongs to right there. One pass serves all queries, so many patterns cost
 * little more than one. */
#include "anchors.h"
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
static const double PER_PLACE[CPU_LEVELS] = {54, 54, 36, 27, 18}, PER_COMPARE[CPU_LEVELS] = {36, 36, 24, 18, 15};
static const double SECOND_CACHE = 130000; /* with more words the table and the seeds don't fit in there */
/* More words are looked for in several passes: otherwise memory is too slow for them. Those found by rank need the
 * least of it, and with anchors every pass has to find these again. */
static double passes_for(double words, Shape s) {
    double most = s.anchored ? 6e6 : s.letters <= RANKS_MOST_LETTERS ? 3e6 : 1.5e6;
    return ceil(fmax(words, 1) / most);
}
/* Larger tables of pairs don't fit into the second cache. */
static bool use_pairs(int letters, int step) { return step <= 2 && letters >= step && pair_table_size(letters, step) <= 1 << 20; }

static double word_count(int letters) { return (double)(1ull << 2 * letters); }

/* For looking at one position; `delay`: see word_filter_delay. The processor does other things while it waits for a
 * gather, so only a part of the delay counts, or only the longer one of it and of loading from a large table: measured where a gather takes four times as long as usual. */
static double per_position(int letters, int step, double words, int cpu, double delay) {
    if (use_pairs(letters, step)) { /* one load for two positions */
        static const double base[CPU_LEVELS] = {1.1, 1.1, .27, .26, .26}, more[CPU_LEVELS] = {.05, .05, .02, .03, .03};
        double larger = fmax(0, log2((double)pair_table_size(letters, step) / 65536)), share = words / (double)(1ull << 2 * letters);
        return base[cpu] + fmax(more[cpu] * larger, delay * .48) + (cpu == 2 ? fmin(.2, 30 * share) : 0);
    }
    static const double base[CPU_LEVELS] = {1.75, 1.75, .47, .37, .36}, more[CPU_LEVELS] = {.025, .025, .012, .011, .008};
    double size = words > 5000 ? .12 * log2(words / 5000) : 0; /* the table leaves the first cache */
    /* a table with a bit for every word (make_table) grows no further */
    double most = letters <= RANKS_MOST_LETTERS ? word_count(letters) / 32 : INFINITY;
    if (words > SECOND_CACHE) size += log2(fmax(fmin(words, most) / SECOND_CACHE, 1));
    if (cpu >= 2 && step > 16) size += .35; /* letters loaded one by one */
    return base[cpu] + size + more[cpu] * step + delay * (cpu == 2 ? .8 : .67) * (step > 16 ? .5 : 1);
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

/* The words next to anchors on one side. */
typedef struct {
    Anchor anchor;
    Ranks ranks;
    int64_t shift; /* a word begins so many letters behind the anchor's place */
    bool any;
} AnchorTable;

typedef struct {
    const Genome *g;
    Shape shape;
    bool any; /* words that are not next to anchors */
    Table table;
    AnchorTable anchored[2]; /* on the left, on the right */
    WordFilterFn filter;
    int64_t chunk; /* positions per task */
    Checker *check; /* one per thread */
} Scan;

/* --- choosing ------------------------------------------------------------- */
static const int steps[] = {1, 2, 4, 8, 12, 16, 20, 24, 32, 48, 64};
static int most_letters(int step) { return step == 1 ? 13 : step == 2 ? 14 : 16; } /* see word_filter.h */

/* For tests and measurements: MINIDNA_WORDS=LETTERS,STEP or LETTERS,STEP,ANCHORED; LETTERS 0: only anchored words */
static bool shape_given(Shape *shape) {
    const char *given = setting("MINIDNA_WORDS");
    Shape s = {0};
    if (!given || sscanf(given, "%d,%d,%d", &s.letters, &s.step, &s.anchored) < 2) return false;
    if (s.anchored && (s.anchored < 4 || s.anchored > RANKS_MOST_LETTERS)) return false;
    if (s.anchored && !s.letters && s.step == 1) {
        *shape = s;
        return true;
    }
    if (s.letters < 1 || (s.step != 1 && s.step != 2 && (s.step < 4 || s.step > 64 || s.step % 4)) || s.letters > most_letters(s.step))
        return false;
    *shape = s;
    return true;
}

enum { SAMPLE = 64 };
/* What does not change while shapes are compared. Few queries stand for all. */
typedef struct {
    const Query *use[SAMPLE];
    double other[SAMPLE]; /* the time for each with scan_letters */
    int64_t sample, k;
    double share; /* of all queries: one pass serves all */
    double letters, anchors[2];
    double delay; /* see word_filter_delay; 0 until it is measured */
    bool measured;
    int cpu;
    Shape best;
    double best_time; /* for the sample */
} Choice;

/* Finding the anchors of one side, and what else does not depend on the words: per letter; per anchor for looking up its word. */
static const double FIND_ANCHORS[CPU_LEVELS] = {.27, .27, .17, .17, .07}, PER_ANCHOR[CPU_LEVELS] = {1.4, 1.4, 1.5, 1.4, .8};

static double anchors_time(const Choice *c, int letters) {
    double time = 0, far = letters > 11 ? 2 : letters == 11 ? .4 : 0; /* the bits of longer words are not in the first caches */
    for (int side = 0; side < 2; side++)
        if (c->anchors[side] > 0) time += c->letters * FIND_ANCHORS[c->cpu] + c->anchors[side] * (PER_ANCHOR[c->cpu] + far) + word_count(letters) * .05;
    return time;
}

static void try_shape(Choice *b, Shape s, double fewest) {
    double positions = s.letters ? b->letters / s.step : 0, always = s.anchored ? anchors_time(b, s.anchored) : 0;
    double least = (positions * (s.letters ? per_position(s.letters, s.step, 0, b->cpu, b->delay) : 0) + always) * b->share;
    double time = least, cost = 0, words = 0, more = 0;
    if (least + fewest >= b->best_time) return;
    SeedCosts c = {PER_WORD, PER_PLACE[b->cpu], PER_COMPARE[b->cpu], positions, {b->anchors[0], b->anchors[1]}, true};
    Cuts cuts = {0};
    for (int64_t i = 0; i < b->sample && time < b->best_time; i++) {
        Cut cut = seeds_cut_again(&cuts, b->use[i], b->k, s, &c, fmin(b->other[i], b->best_time - time), &cost);
        if (cut.parts) time += cost, words += cut.words, more += cut.anchor_words;
        else time += b->other[i];
    }
    double passes = passes_for((words + more) / b->share, s), each = words / b->share / passes;
    time += always * (passes - 1) * b->share;
    if (s.letters) {
        time += (positions * per_position(s.letters, s.step, each, b->cpu, b->delay) * passes + always) * b->share - least;
        if (use_pairs(s.letters, s.step)) time += .1 * (double)pair_table_size(s.letters, s.step) * passes * b->share; /* emptying the table */
        /* the seed of a candidate then has to be loaded first */
        if (each > SECOND_CACHE)
            time += positions * words / word_count(s.letters) * (s.letters <= RANKS_MOST_LETTERS ? 1 : 5) * log2(each / SECOND_CACHE);
    }
    if (time >= b->best_time) return;
    if (!b->measured) { /* that takes several microseconds, and a delay only makes it worse: not before a shape would win without it */
        b->measured = true, b->delay = word_filter_delay(b->cpu);
        if (b->delay > 0) {
            try_shape(b, s, fewest);
            return;
        }
    }
    b->best_time = time, b->best = s;
}

/* The fastest shape for these queries, and its time; step 0: none is faster
 * than scan_letters for all of them, or than `limit`. */
static Shape choose_shape(const Genome *g, const Query *q, int64_t n, int64_t k, int cpu, double limit, double *expected) {
    Choice c = {.sample = min64(n, SAMPLE), .k = k, .letters = (double)g->letters, .cpu = cpu};
    double all = 0;
    for (int64_t i = 0; i < c.sample; i++) c.use[i] = &q[i * n / c.sample], all += c.other[i] = scan_letters_time(g, c.use[i], k);
    c.share = (double)c.sample / (double)n;
    *expected = all / c.share;
    if (*expected < FIXED) return c.best;
    c.best_time = fmin(all, limit * c.share) - FIXED * c.share;
    if (c.best_time <= 0) return c.best;
    enum { FIRST_ANCHORED = 9 };
    int most_anchored = 0;
    if (query_has_exact(&q[0])) {
        double shares[2] = {anchor_of(q, n, false).share, anchor_of(q, n, true).share};
        for (int side = 0; side < 2; side++) c.anchors[side] = shares[side] * c.letters;
        if (fmax(shares[0], shares[1]) < .3) most_anchored = RANKS_MOST_LETTERS;
    }
    for (int anchored = 0; anchored <= most_anchored; anchored = anchored ? anchored + 1 : FIRST_ANCHORED) {
        if (anchored) try_shape(&c, (Shape){.step = 1, .anchored = anchored}, 0);
        for (size_t s = 0; s < sizeof steps / sizeof *steps; s++) {
            /* a part with e errors makes at least e + 1 words per offset, however long they are */
            double fewest = 0;
            for (int64_t i = 0; !anchored && i < c.sample; i++) fewest += fmin(c.other[i], (double)((k + 1) * steps[s]) * PER_WORD);
            for (int letters = MIN_LETTERS; letters <= most_letters(steps[s]); letters++)
                try_shape(&c, (Shape){.letters = letters, .step = steps[s], .anchored = anchored}, fewest);
        }
    }
    if (c.best.step) *expected = c.best_time / c.share + FIXED;
    return c.best;
}

double scan_seeds_time(const Genome *g, const Query *q, int64_t n, int64_t k, double limit, Shape *shape) {
    double time;
    *shape = choose_shape(g, q, n, k, cpu_level(), limit, &time);
    return time;
}

/* --- the table ------------------------------------------------------------ */
/* Puts seeds whose words end alike beside each other: those are neighbours in every table that goes by the word
 * itself, so making one of many seeds then stays inside of the caches. */
static void sort_roughly(Seeds *s, int letters) {
    enum { GROUPS = 256 };
    const int shift = 2 * letters - 8;
    int64_t at[GROUPS] = {0}, before = 0;
    for (int64_t i = 0; i < s->count; i++) at[s->s[i].word >> shift]++;
    for (int g = 0; g < GROUPS; g++) before += at[g], at[g] = before - at[g];
    Seed *sorted = xmalloc((size_t)s->count * sizeof *sorted);
    for (int64_t i = 0; i < s->count; i++) sorted[at[s->s[i].word >> shift]++] = s->s[i];
    xfree(s->s);
    s->s = sorted, s->cap = s->count;
}

static Table make_table(Seeds *s, int letters, int step, int threads) {
    enum { WORTH_SORTING = 500000 };
    if (s->count > WORTH_SORTING && letters >= MIN_LETTERS && ranks_fit(s->count, letters)) sort_roughly(s, letters);
    int bits = MIN_BITS; /* 32 per word, but only 16 where the table is larger than half of the second cache */
    while (bits < MAX_BITS && s->count << (bits < LARGE_BITS ? 5 : 4) > 1ll << bits) bits++;
    Table t = {.ranked = ranks_fit(s->count, letters), .factor = WORD_HASH, .shift = 32 - bits, .shift_second = 27 - bits};
    if (t.ranked) t.ranks = ranks_make(s->s, s->count, letters, s->count < RANKS_WORTH ? 1 : threads);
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
static void look_at_anchors(const Scan *c, const AnchorTable *a, Checker *check, int64_t from, int64_t end) {
    enum { LETTERS = RANKS_MOST_PLACES };
    uint32_t place[LETTERS + 64];
    for (; from < end; from += LETTERS) {
        int64_t n = anchors_find(&a->anchor, c->g->packed, from, (min64(end - from, LETTERS) + 63) / 64 * 64, check->level, place);
        while (n && from + place[n - 1] >= end) n--;
        n = anchors_with_word(a->ranks.bits, a->ranks.mask, c->g->packed, from, a->shift, place, n, check->level);
        ranks_look_up(&a->ranks, check, c->g->packed, from + a->shift, place, n);
    }
}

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
    for (int side = 0; side < 2; side++)
        if (c->anchored[side].any) look_at_anchors(c, &c->anchored[side], check, from, end);
    while (c->any && from < end) {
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
static void look_for(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Shape shape, Seeds *seeds, const Seeds *anchored,
                     Windows *windows) {
    Scan c = {.g = g, .shape = shape, .any = seeds->count > 0};
    if (c.any) c.table = make_table(seeds, shape.letters, shape.step, o->threads);
    c.filter = word_filter(cpu_level(), c.table.pairs);
    for (int side = 0; side < 2; side++) {
        if (!anchored[side].count) continue;
        c.anchored[side] = (AnchorTable){anchor_of(q, n, side), ranks_make(anchored[side].s, anchored[side].count, shape.anchored, anchored[side].count < RANKS_WORTH ? 1 : o->threads), side ? -shape.anchored : 0, true};
    }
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
    if (c.any) free_table(&c.table);
    for (int side = 0; side < 2; side++)
        if (c.anchored[side].any) ranks_free(&c.anchored[side].ranks);
}

void scan_seeds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    int cpu = cpu_level();
    double time = 0;
    Shape shape = {.letters = o->words.letters, .step = o->words.step, .anchored = o->words.anchored};
    if (!o->words.known) shape = choose_shape(g, q, n, o->k, cpu, INFINITY, &time);
    bool given = shape_given(&shape);
    Seeds seeds = {0}, anchored[2] = {{0}, {0}};
    if (!query_has_exact(&q[0]) && shape.anchored) shape.anchored = 0, shape.step = shape.letters ? shape.step : 0;
    SeedCosts costs = {.per_word = PER_WORD, .per_place = PER_PLACE[cpu], .per_compare = PER_COMPARE[cpu], .positions = (double)g->letters / (double)max64(shape.step, 1)};
    for (int side = 0; shape.anchored && side < 2; side++) costs.anchors[side] = anchor_of(q, n, side).share * (double)g->letters;
    trace("words of %d letters at every %d. position, of %d at anchors", shape.letters, shape.step, shape.anchored);
    Cut *cut = xcalloc((size_t)n, sizeof *cut);
    Cuts cuts = {0};
    int64_t rest = 0; /* queries that are faster without seeds, */
    bool *seeded = xcalloc((size_t)n, sizeof *seeded); /* and the others */
    double words = 0;
    for (int64_t i = 0; i < n; i++) {
        double cost;
        if (shape.step) cut[i] = seeds_cut_again(&cuts, &q[i], o->k, shape, &costs, given ? INFINITY : scan_letters_time(g, &q[i], o->k), &cost);
        words += cut[i].words + cut[i].anchor_words;
        seeded[i] = cut[i].parts;
        rest += !seeded[i];
    }
    if (rest) scan_letters(g, q, n, seeded, o, windows);
    xfree(seeded);
    double passes = passes_for(words, shape), each = words / passes; /* per pass */
    trace("%.0f words in passes of %.0f, %lld queries scanned without", words, each, (long long)rest);
    for (int64_t from = 0, to; from < n; from = to) {
        /* the last pass takes everything that is left: a few words more cost less than one more pass */
        for (words = 0, to = from; to < n && (passes <= 1 || words < each); to++) words += cut[to].words + cut[to].anchor_words;
        passes--;
        seeds_list_all(&seeds, anchored, q, cut, from, to, o->k, shape, o->threads);
        int64_t listed = seeds.count + anchored[0].count + anchored[1].count;
        if (!listed) continue;
        trace("%lld seeds, %lld of them at anchors", (long long)listed, (long long)(listed - seeds.count));
        look_for(g, q, n, o, shape, &seeds, anchored, windows);
        seeds_free(&seeds), seeds_free(&anchored[0]), seeds_free(&anchored[1]);
    }
    xfree(cut);
}
