/* The scan methods "triples" and "nibbles" for a few queries: seeds like in
 * scan_seeds.c, but found with a filter for three letters at a time
 * (triple_filter.h) or two (nibble_filter.h). A pass is several times faster,
 * but serves only one query, or some with few words together. */
#include "buckets.h"
#include "check.h"
#include "nibble_filter.h"
#include "scan.h"
#include "triple_filter.h"
#include "util.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum {
    CHUNK = 1 << 19, /* bytes per task */
    BLOCK = 1 << 13, /* bytes looked at for one query after the other, so that they stay in the first cache */
    MIN_BUCKET_BITS = 10, MAX_BUCKET_BITS = 15,
    MOST_WORDS = 20000,
};
typedef enum { NIBBLES, THREES } Kind; /* THREES: triples */
static const Shape shape = {.letters = 12, .step = 4, .open = true};

/* Nanoseconds, like in scan_seeds.c. READING is for the first pass only. */
static const double PER_WORD = 170, PER_PLACE[CPU_LEVELS] = {48, 48, 36, 24, 20}, PER_COMPARE[CPU_LEVELS] = {32, 32, 24, 16, 14}, PER_LOOK_UP = 6, READING = .04, FIXED = 40000;

/* One query, or a few: the filter, and the seeds sorted by the hash of their first letters. */
typedef struct {
    union {
        NibbleFilter nibbles;
        TripleFilter triples;
    } filter;
    Buckets buckets;
    uint8_t begin[1 << 13]; /* a bit for the first 8 letters of every seed */
} Pass;

typedef struct {
    const Genome *g;
    Pass *pass;
    int64_t passes, chunk;
    Kind kind;
    union {
        NibbleFilterFn nibbles;
        TripleFilterFn triples;
    } look;
    Checker *check; /* one per thread */
} Scan;

static double make_pass(Pass *p, const Seed *s, int64_t n, int64_t positions, Kind kind) {
    int bits = MIN_BUCKET_BITS;
    while (bits < MAX_BUCKET_BITS && 1 << bits < n * 2) bits++;
    p->buckets = buckets_make(s, n, bits);
    memset(p->begin, 0, sizeof p->begin);
    for (int64_t i = 0; i < n; i++) {
        uint32_t known = s[i].ref.letters < 8 ? 1u << 2 * s[i].ref.letters : 1u << 16;
        for (uint32_t w = s[i].word & (known - 1); w < 1u << 16; w += known) p->begin[w / 8] |= (uint8_t)(1u << w % 8);
    }
    return kind == NIBBLES ? nibble_filter_make(&p->filter.nibbles, s, n, cpu_level(), positions) : triple_filter_make(&p->filter.triples, s, n, positions);
}

static int64_t look(const Scan *c, const Pass *p, const uint8_t *packed, int64_t count, uint16_t *found) {
    return c->kind == NIBBLES ? c->look.nibbles(&p->filter.nibbles, packed, count, found)
                              : c->look.triples(&p->filter.triples, packed, count, found);
}

static void do_chunk(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    Checker *check = &c->check[worker];
    const uint8_t *packed = c->g->packed;
    int64_t bytes = c->g->letters / 4 + 1, from = task * c->chunk, end = min64(from + c->chunk, bytes);
    uint16_t found[BLOCK + 64];
    checker_begin(check, from * 4, min64(end * 4, c->g->letters));
    for (; from < end; from += BLOCK) {
        /* up to 63 bytes too many: there are PACKED_PAD of them */
        int64_t count = (min64(end - from, BLOCK) + 63) / 64 * 64;
        for (int64_t p = 0; p < c->passes; p++) {
            const Pass *pass = &c->pass[p];
            int64_t n = look(c, pass, packed + from, count, found);
            /* a second look, at 8 letters together; without a branch, because it often says no */
            uint32_t place[BUCKETS_MOST_PLACES + 1];
            for (int64_t i = 0; i < n;) {
                int64_t kept = 0, end_now = min64(n, i + BUCKETS_MOST_PLACES);
                for (; i < end_now; i++) {
                    uint16_t w;
                    memcpy(&w, packed + from + found[i], 2);
                    place[kept] = 4u * found[i];
                    kept += pass->begin[w / 8] >> w % 8 & 1;
                }
                buckets_look_up(&pass->buckets, check, packed, from * 4, place, kept);
            }
        }
    }
    checker_flush(check);
}

static SeedCosts costs_of(const Genome *g) {
    return (SeedCosts){.per_word = PER_WORD, .per_place = PER_PLACE[cpu_level()], .per_compare = PER_COMPARE[cpu_level()], .positions = (double)g->letters / 4};
}

/* The queries that share a pass. */
typedef struct {
    double words, chance;
    int64_t parts;
    bool exact; /* all their parts are without errors */
} Share;

/* Nanoseconds per position for looking at a pass. The second look asks a table
 * of all 8 letters; those of places that pass by chance are a little more
 * often in there than others. */
static double look_time(Share s, Kind kind) {
    NibbleCosts c = kind == NIBBLES ? nibble_filter_costs(cpu_level()) : (NibbleCosts){TRIPLE_FIXED, TRIPLE_ROUND, TRIPLE_PASSED};
    double best = INFINITY, in_table = 1 - exp(-s.words / 65536);
    for (int rounds = 1; rounds <= MOST_ROUNDS; rounds *= 2) {
        double passes = kind == NIBBLES ? nibble_filter_guess(s.words, s.chance, (int)s.parts, s.exact, rounds)
                                     : triple_filter_guess(s.words, s.chance, s.parts, s.exact, rounds);
        best = fmin(best, c.fixed + rounds * c.round + passes * c.passed + fmin(passes, s.chance + 1.5 * passes * in_table) * PER_LOOK_UP);
    }
    return best;
}

/* Whether the next query joins the pass; else a new one begins with it. With
 * nibbles only queries whose parts are all exact share one, as long as they
 * have few words together: those say more than words with errors. */
static bool joins(Share *s, Cut cut, int64_t k, Kind kind) {
    enum { MOST_SHARED = 256 };
    Share alone = {cut.words, cut.chance, cut.parts, cut.parts == k + 1};
    Share both = {s->words + cut.words, s->chance + cut.chance, s->parts + cut.parts, s->exact && alone.exact};
    bool yes = false;
    if (s->parts && kind == NIBBLES) yes = both.exact && both.words <= MOST_SHARED;
    if (s->parts && kind == THREES) yes = look_time(both, kind) < look_time(*s, kind) + look_time(alone, kind);
    *s = yes ? both : alone;
    return yes;
}

/* The passes of one kind, while queries are added. */
typedef struct {
    double time, last; /* last: of the pass so far, not in `time` yet */
    Share share;
} Passes;

static void add_query(Passes *p, Cut cut, double cost, int64_t k, double positions, Kind kind) {
    if (!joins(&p->share, cut, k, kind)) p->time += p->last;
    p->last = positions * look_time(p->share, kind);
    p->time += cost;
}

void scan_few_times(const Genome *g, const Query *q, int64_t n, int64_t k, double limit, double *nibbles, double *triples) {
    SeedCosts costs = costs_of(g);
    double begin = FIXED + costs.positions * READING, cost = 0;
    Passes p[2] = {{.time = begin}, {.time = begin}};
    Cut cut;
    Cuts cuts = {0};
    bool have_triples = cpu_level() >= 4;
    *nibbles = *triples = INFINITY;
    for (int64_t i = 0; i < n; i++) {
        /* one query that takes that long on its own is enough to know that others are faster */
        cut = seeds_cut_again(&cuts, &q[i], k, shape, &costs, limit, &cost);
        if (!cut.parts || cut.words > MOST_WORDS) return;
        add_query(&p[NIBBLES], cut, cost, k, costs.positions, NIBBLES);
        if (have_triples) add_query(&p[THREES], cut, cost, k, costs.positions, THREES);
    }
    *nibbles = p[NIBBLES].time + p[NIBBLES].last;
    if (have_triples) *triples = p[THREES].time + p[THREES].last;
}

static void scan(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows, Kind kind) {
    static const char *const names[] = {"nibbles", "triples"};
    Scan c = {.g = g, .kind = kind};
    if (kind == NIBBLES) c.look.nibbles = nibble_filter(cpu_level());
    if (kind == THREES) c.look.triples = triple_filter(cpu_level());
    Seeds seeds = {0};
    SeedCosts costs = costs_of(g);
    char *memory = xmalloc((size_t)n * sizeof(Pass) + 64);
    c.pass = (Pass *)(void *)(memory + (64 - (uintptr_t)memory % 64));
    double chance = 0;
    Share share = {0};
    Cut cut;
    Cuts cuts = {0};
    int64_t rest = 0; /* queries that are faster without seeds, */
    bool *seeded = xcalloc((size_t)n, sizeof *seeded); /* and the others */
    for (int64_t i = 0; i < n; i++) {
        double cost;
        cut = seeds_cut_again(&cuts, &q[i], o->k, shape, &costs, scan_letters_time(g, &q[i], o->k), &cost);
        if (!cut.parts) {
            rest++;
            continue;
        }
        seeded[i] = true;
        if (!joins(&share, cut, o->k, kind) && seeds.count) {
            chance += make_pass(&c.pass[c.passes++], seeds.s, seeds.count, g->letters / 4, kind);
            seeds.count = 0;
        }
        seeds_list(&seeds, NULL, &q[i], (uint32_t)i, o->k, cut, shape);
    }
    if (rest) scan_letters(g, q, n, seeded, o, windows);
    xfree(seeded);
    if (seeds.count) chance += make_pass(&c.pass[c.passes++], seeds.s, seeds.count, g->letters / 4, kind);
    trace("%s: %lld passes, %.4f %% of the positions pass by chance", names[kind], (long long)c.passes, chance * 100);
    if (c.passes) {
        c.chunk = o->piece ? o->piece * 64 : CHUNK;
        c.check = xmalloc((size_t)o->threads * sizeof *c.check);
        for (int i = 0; i < o->threads; i++) checker_init(&c.check[i], g, q, n, o->k, &seeds);
        run_tasks(o->threads, (g->letters / 4 + c.chunk) / c.chunk, do_chunk, &c);
        trace("scanned");
        checkers_finish(c.check, o->threads, windows);
        xfree(c.check);
    }
    for (int64_t i = 0; i < c.passes; i++) buckets_free(&c.pass[i].buckets);
    xfree(memory);
    seeds_free(&seeds);
}

void scan_nibbles(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    scan(g, q, n, o, windows, NIBBLES);
}

void scan_triples(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    scan(g, q, n, o, windows, THREES);
}
