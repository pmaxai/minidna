/* The scan methods "triples", "nibbles" and "bytes": seeds like in
 * scan_seeds.c, but found with a filter for three letters at a time
 * (triple_filter.h), two (nibble_filter.h) or four (byte_filter.h). They are
 * several times faster per pass, but one pass serves only a few queries. */
#include "byte_filter.h"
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
    MOST_WORDS = 2200, /* more fill the 8 groups of the byte filter so that it lets nearly everything pass */
    MOST_WORDS_OTHERS = 20000,
};
typedef enum { FOURS, TWOS, THREES } Kind;
static const Shape shape = {12, 4, true};

/* Nanoseconds, like in scan_seeds.c. A candidate of the byte filter comes with
 * about 8 places where the filter was wrong; for the nibble filter these are
 * counted on their own. READING is for the first query only. */
static const double PER_WORD = 100, PER_CANDIDATE = 120, PER_POSITION = .1, READING = .18, FIXED = 40000;
static const double PER_CANDIDATE_OTHERS[4] = {100, 100, 70, 55}, READING_OTHERS = .1, PER_LOOK_UP = 10;

/* One query, or a few: the filter, and the seeds sorted by the hash of their first letters. */
typedef struct {
    union {
        ByteFilter bytes;
        NibbleFilter nibbles;
        TripleFilter triples;
    } filter;
    Seed *seed;
    uint32_t *first;
    uint32_t mask; /* the letters that all seeds have */
    int shift;     /* 32 - log2(number of buckets) */
    uint8_t begin[1 << 13]; /* a bit for the first 8 letters of every seed */
} Pass;

typedef struct {
    const Genome *g;
    Pass *pass;
    int64_t passes, chunk;
    Kind kind;
    union {
        ByteFilterFn bytes;
        NibbleFilterFn nibbles;
        TripleFilterFn triples;
    } look;
    Checker *check; /* one per thread */
} Scan;

static uint32_t bucket(const Pass *p, uint32_t word) { return (word & p->mask) * 0x9e3779b1u >> p->shift; }

static double make_pass(Pass *p, const Seed *s, int64_t n, const Query *q, Kind kind) {
    int least = SEED_MAX_LETTERS;
    for (int64_t i = 0; i < n; i++) least = s[i].letters < least ? s[i].letters : least;
    p->mask = (1u << 2 * least) - 1;
    int bits = MIN_BUCKET_BITS;
    while (bits < MAX_BUCKET_BITS && 1 << bits < n * 2) bits++;
    p->shift = 32 - bits;
    p->first = xcalloc(((size_t)1 << bits) + 2, sizeof *p->first);
    p->seed = xmalloc((size_t)n * sizeof *p->seed);
    uint32_t *next = p->first + 2; /* counting sort, as in scan_seeds.c */
    for (int64_t i = 0; i < n; i++) next[bucket(p, s[i].word)]++;
    for (int b = 1; b < 1 << bits; b++) next[b] += next[b - 1];
    next = p->first + 1;
    for (int64_t i = 0; i < n; i++) p->seed[next[bucket(p, s[i].word)]++] = s[i];
    memset(p->begin, 0, sizeof p->begin);
    for (int64_t i = 0; i < n; i++) {
        uint32_t known = s[i].letters < 8 ? 1u << 2 * s[i].letters : 1u << 16;
        for (uint32_t w = s[i].word & (known - 1); w < 1u << 16; w += known) p->begin[w / 8] |= (uint8_t)(1u << w % 8);
    }
    if (kind == TWOS) return nibble_filter_make(&p->filter.nibbles, s, n, cpu_level());
    if (kind == THREES) return triple_filter_make(&p->filter.triples, s, n);
    return byte_filter_make(&p->filter.bytes, s, n, q);
}

static int64_t look(const Scan *c, const Pass *p, const uint8_t *packed, int64_t count, uint16_t *found) {
    if (c->kind == TWOS) return c->look.nibbles(&p->filter.nibbles, packed, count, found);
    if (c->kind == THREES) return c->look.triples(&p->filter.triples, packed, count, found);
    return c->look.bytes(&p->filter.bytes, packed, count, found);
}

static void look_up(const Pass *p, Checker *check, uint32_t text, int64_t pos) {
    uint32_t b = bucket(p, text);
    for (uint32_t i = p->first[b]; i < p->first[b + 1]; i++)
        if (!((p->seed[i].word ^ text) << (32 - 2 * p->seed[i].letters))) checker_add(check, &p->seed[i], pos);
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
            int64_t kept = 0;
            for (int64_t i = 0; i < n; i++) {
                uint16_t at = found[i], w;
                memcpy(&w, packed + from + at, 2);
                found[kept] = at;
                kept += pass->begin[w / 8] >> w % 8 & 1;
            }
            for (int64_t i = 0; i < kept; i++) {
                int64_t pos = (from + found[i]) * 4;
                if (pos < c->g->letters) look_up(pass, check, (uint32_t)genome_letters32(packed, pos), pos);
            }
        }
    }
    checker_flush(check);
}

static SeedCosts costs_of(const Genome *g, Kind kind) {
    return (SeedCosts){PER_WORD, kind == FOURS ? PER_CANDIDATE : PER_CANDIDATE_OTHERS[cpu_level()], (double)g->letters / 4};
}

double scan_bytes_time(const Genome *g, const Query *q, int64_t n, int64_t k) {
    if (!cpu_byte_tables()) return INFINITY;
    SeedCosts costs = costs_of(g, FOURS);
    double time = FIXED + costs.positions * READING;
    for (int64_t i = 0; i < n; i++) {
        double cost;
        Cut cut = seeds_cut(&q[i], k, shape, &costs, &cost);
        if (!cut.parts || cut.words > MOST_WORDS) return INFINITY;
        time += cost + costs.positions * PER_POSITION;
    }
    return time;
}

/* The queries that share a pass. */
typedef struct {
    double words, chance;
    int64_t parts;
    bool exact; /* all their parts are without errors */
} Share;

/* Nanoseconds per position for looking at a pass. After the filter and the
 * second look about 8 times as many places are left as have a word. */
static double look_time(Share s, Kind kind) {
    NibbleCosts c = kind == TWOS ? nibble_filter_costs(cpu_level()) : (NibbleCosts){0, TRIPLE_ROUND, TRIPLE_PASSED};
    double best = INFINITY;
    for (int rounds = 1; rounds <= MOST_ROUNDS; rounds *= 2) {
        double passes = kind == TWOS ? nibble_filter_guess(s.words, s.chance, (int)s.parts, s.exact, rounds)
                                     : triple_filter_guess(s.words, s.chance, s.parts, s.exact, rounds);
        best = fmin(best, c.fixed + rounds * c.round + passes * c.passed + fmin(passes, 8 * s.chance) * PER_LOOK_UP);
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
    if (s->parts && kind == TWOS) yes = both.exact && both.words <= MOST_SHARED;
    if (s->parts && kind == THREES) yes = look_time(both, kind) < look_time(*s, kind) + look_time(alone, kind);
    *s = yes ? both : alone;
    return yes;
}

static double shared_time(const Genome *g, const Query *q, int64_t n, int64_t k, Kind kind) {
    SeedCosts costs = costs_of(g, kind);
    double time = FIXED + costs.positions * READING_OTHERS, last = 0; /* last: for the pass so far */
    Share share = {0};
    for (int64_t i = 0; i < n; i++) {
        double cost;
        Cut cut = seeds_cut(&q[i], k, shape, &costs, &cost);
        if (!cut.parts || cut.words > MOST_WORDS_OTHERS) return INFINITY;
        if (!joins(&share, cut, k, kind)) time += last;
        last = costs.positions * look_time(share, kind);
        time += cost;
    }
    return time + last;
}

double scan_nibbles_time(const Genome *g, const Query *q, int64_t n, int64_t k) { return shared_time(g, q, n, k, TWOS); }

double scan_triples_time(const Genome *g, const Query *q, int64_t n, int64_t k) {
    return cpu_byte_tables() ? shared_time(g, q, n, k, THREES) : INFINITY;
}

static void scan(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows, Kind kind) {
    static const char *const names[] = {"bytes", "nibbles", "triples"};
    Scan c = {.g = g, .kind = kind};
    if (kind == FOURS) c.look.bytes = byte_filter();
    if (kind == TWOS) c.look.nibbles = nibble_filter(cpu_level());
    if (kind == THREES) c.look.triples = triple_filter();
    Seeds seeds = {0};
    SeedCosts costs = costs_of(g, kind);
    char *memory = xmalloc((size_t)n * sizeof(Pass) + 64);
    c.pass = (Pass *)(void *)(memory + (64 - (uintptr_t)memory % 64));
    double chance = 0;
    Share share = {0};
    int64_t before = 0; /* the query that the waiting seeds belong to, or the last of several */
    for (int64_t i = 0; i < n; i++) {
        double cost;
        Cut cut = seeds_cut(&q[i], o->k, shape, &costs, &cost);
        if (!cut.parts || cost > scan_lanes_time(g, &q[i], o->k)) {
            scan_lanes(g, &q[i], 1, o, &windows[i]);
            continue;
        }
        if (!joins(&share, cut, o->k, kind) && seeds.count) {
            chance += make_pass(&c.pass[c.passes++], seeds.s, seeds.count, &q[before], kind);
            seeds.count = 0;
        }
        seeds_list(&seeds, &q[i], (uint32_t)i, o->k, cut, shape);
        before = i;
    }
    if (seeds.count) chance += make_pass(&c.pass[c.passes++], seeds.s, seeds.count, &q[before], kind);
    trace("%s: %lld passes, %.4f %% of the positions pass by chance", names[kind], (long long)c.passes, chance * 100);
    if (c.passes) {
        c.chunk = o->piece ? o->piece * 64 : CHUNK;
        c.check = xmalloc((size_t)o->threads * sizeof *c.check);
        for (int i = 0; i < o->threads; i++) checker_init(&c.check[i], g, q, n, o->k);
        run_tasks(o->threads, (g->letters / 4 + c.chunk) / c.chunk, do_chunk, &c);
        trace("scanned");
        checkers_finish(c.check, o->threads, windows);
        xfree(c.check);
    }
    for (int64_t i = 0; i < c.passes; i++) xfree(c.pass[i].seed), xfree(c.pass[i].first);
    xfree(memory);
    xfree(seeds.s);
}

void scan_bytes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    scan(g, q, n, o, windows, FOURS);
}

void scan_nibbles(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    scan(g, q, n, o, windows, TWOS);
}

void scan_triples(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    scan(g, q, n, o, windows, THREES);
}
