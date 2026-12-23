/* The scan method "seeds": lists the seeds (seeds.h) of all queries, looks up
 * the words of the genome in one pass, and checks the queries that a word
 * belongs to right there. One pass serves all queries, so many patterns cost
 * little more than one. */
#include "scan.h"
#include "seeds.h"
#include "util.h"
#include "word_filter.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum {
    CHUNK = 1 << 21,       /* letters per task */
    BLOCK = 1 << 12,       /* positions filtered at once */
    MIN_LETTERS = 6,
    MIN_BITS = 13, MAX_BITS = 24,
};

/* Nanoseconds, measured on one processor; only their proportions matter. */
static const double PER_WORD = 12, PER_CANDIDATE = 60, PER_SCANNED = 0.35;
static double per_position(int step, int cpu) { return (cpu >= 3 ? .4 : cpu ? .6 : 1.3) + .03 * step; }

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
    uint32_t query;
    Window w;
} Survivor;

typedef struct {
    Survivor *s;
    int64_t count, cap;
    int32_t *last;  /* per query: its newest survivor in this chunk, or -1 */
    int64_t *spent; /* per query: letters checked in this chunk */
} Workspace;

typedef struct {
    const Genome *g;
    const Query *q;
    int64_t n, k;
    Shape shape;
    Table table;
    WordFilterFn filter;
    int64_t chunk; /* positions per task */
    Workspace *ws;
} Scan;

/* --- choosing ------------------------------------------------------------- */
static double scan_time(const Query *q, const Genome *g) { return PER_SCANNED * (double)q->words * (double)g->letters; }

static Shape choose_shape(const Genome *g, const Query *q, int64_t n, int64_t k, int cpu) {
    static const int steps[] = {1, 2, 4, 8, 12, 16, 20, 24, 32, 48, 64};
    enum { SAMPLE = 64 };
    Shape best = {0};
    double best_time = 0;
    int64_t sample = min64(n, SAMPLE);
    for (int64_t i = 0; i < sample; i++) best_time += scan_time(&q[i * n / sample], g);
    for (size_t s = 0; s < sizeof steps / sizeof *steps; s++) {
        int most = steps[s] == 1 ? 13 : steps[s] == 2 ? 14 : 16;
        double positions = (double)g->letters / steps[s];
        SeedCosts c = {PER_WORD, PER_CANDIDATE, positions};
        for (int letters = MIN_LETTERS; letters <= most; letters++) {
            double time = positions * per_position(steps[s], cpu) * (double)sample / (double)n, cost = 0;
            const Query *before = NULL;
            for (int64_t i = 0; i < sample && time < best_time; i++) {
                const Query *now = &q[i * n / sample];
                if (!before || before->m != now->m || !before->plain || !now->plain)
                    seeds_cut(now, k, letters, steps[s], &c, &cost);
                before = now;
                time += fmin(cost, scan_time(now, g));
            }
            if (time < best_time) best_time = time, best = (Shape){letters, steps[s]};
        }
    }
    return best;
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

/* --- checking ------------------------------------------------------------- */
/* 32 letters from any position on; the caller keeps to the genome. */
static inline uint64_t letters32(const uint8_t *packed, int64_t pos) {
    uint64_t a;
    memcpy(&a, packed + pos / 4, 8);
    int r = (int)(pos % 4) * 2;
    return r ? a >> r | (uint64_t)packed[pos / 4 + 8] << (64 - r) : a;
}

static bool exact_part_there(const Query *q, const Seed *s, const uint8_t *packed, int64_t pos) {
    uint64_t want = 0;
    for (int i = 0; i < s->len; i++) want |= (uint64_t)__builtin_ctz(q->set[s->at - s->left + i]) << (2 * i);
    return !((letters32(packed, pos - s->left) ^ want) << (64 - 2 * s->len));
}

/* Can a query of up to 64 letters end somewhere in [lo, hi) with k errors?
 * Letters like N count as A here, so the answer may be a false yes. */
static bool may_match(const Query *q, const uint8_t *packed, int64_t lo, int64_t hi, int64_t k) {
    uint64_t pv = ~0ull, mv = 0;
    int top = (int)q->m - 1;
    int64_t cost = q->m, least = q->m;
    while (lo < hi) {
        uint64_t text = letters32(packed, lo);
        int64_t end = min64(hi, lo + 32);
        for (; lo < end; lo++, text >>= 2) {
            uint64_t eq = q->eq[text & 3], xv = eq | mv;
            uint64_t xh = (((eq & pv) + pv) ^ pv) | eq;
            uint64_t ph = mv | ~(xh | pv), mh = pv & xh;
            cost += (int64_t)(ph >> top & 1) - (int64_t)(mh >> top & 1);
            ph <<= 1;
            pv = mh << 1 | ~(xv | ph);
            mv = ph & xv;
            least = min64(least, cost);
        }
    }
    return least <= k;
}

static void check(const Scan *c, Workspace *w, const Seed *s, int64_t pos, const Window *chunk) {
    const Query *q = &c->q[s->query];
    if (s->len && (pos < s->left || !exact_part_there(q, s, c->g->packed, pos))) return;
    int64_t lo = max64(pos - s->at - c->k, 0), hi = min64(pos - s->at + q->m + c->k, c->g->letters);
    int32_t last = w->last[s->query];
    Window *before = last >= 0 ? &w->s[last].w : NULL;
    if (before && lo >= before->lo && hi <= before->hi) return;
    if (hi - lo < q->m - c->k) return; /* cut short by an end of the genome */
    if (q->words == 1) {
        int64_t *spent = &w->spent[s->query];
        *spent += hi - lo;
        if (*spent > chunk->hi - chunk->lo) { /* seeds are no help here: take the whole chunk */
            lo = max64(chunk->lo - q->m - c->k, 0);
            hi = min64(chunk->hi + q->m + c->k, c->g->letters);
        } else if (!may_match(q, c->g->packed, lo, hi, c->k)) {
            return;
        }
    }
    if (before && lo <= before->hi && hi >= before->lo) {
        *before = (Window){min64(lo, before->lo), max64(hi, before->hi)};
        return;
    }
    w->s = grow(w->s, &w->cap, w->count + 1, sizeof *w->s);
    w->last[s->query] = (int32_t)w->count;
    w->s[w->count++] = (Survivor){s->query, {lo, hi}};
}

static void look_up(const Scan *c, Workspace *w, uint32_t word, int64_t pos, const Window *chunk) {
    uint32_t b = hash(&c->table, word) >> c->table.down;
    for (uint32_t i = c->table.first[b]; i < c->table.first[b + 1]; i++)
        if (c->table.seed[i].word == word) check(c, w, &c->table.seed[i], pos, chunk);
}

static void do_chunk(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    Workspace *w = &c->ws[worker];
    int step = c->shape.step;
    uint32_t found[BLOCK + 16], mask = word_mask(c->shape.letters);
    int64_t from = task * c->chunk * step, end = min64(from + c->chunk * step, c->g->letters);
    Window chunk = {from, end};
    WordFilter f = {c->g->packed, c->shape.letters, step, c->table.bits, c->table.shift};
    for (int64_t i = 0; i < c->n; i++) w->last[i] = -1;
    memset(w->spent, 0, (size_t)c->n * sizeof *w->spent);
    while (from < end) {
        int64_t count = min64((end - from) / step / 64 * 64, BLOCK);
        if (count) {
            int64_t n = c->filter(&f, from, count, found);
            for (int64_t i = 0; i < n; i++)
                look_up(c, w, (uint32_t)letters32(c->g->packed, from + found[i]) & mask, from + found[i], &chunk);
            from += count * step;
        } else { /* the last few: the filter would read too far */
            look_up(c, w, (uint32_t)letters32(c->g->packed, from) & mask, from, &chunk);
            from += step;
        }
    }
}

/* --- all together --------------------------------------------------------- */
static int by_place(const void *a, const void *b) {
    const Survivor *x = a, *y = b;
    if (x->query != y->query) return x->query < y->query ? -1 : 1;
    return (x->w.lo > y->w.lo) - (x->w.lo < y->w.lo);
}

static void collect(Workspace *ws, int threads, Windows *windows) {
    int64_t n = 0;
    for (int i = 0; i < threads; i++) n += ws[i].count;
    Survivor *all = xmalloc((size_t)n * sizeof *all);
    n = 0;
    for (int i = 0; i < threads; i++) {
        if (ws[i].count) memcpy(all + n, ws[i].s, (size_t)ws[i].count * sizeof *all);
        n += ws[i].count;
    }
    qsort(all, (size_t)n, sizeof *all, by_place);
    for (int64_t i = 0; i < n; i++) windows_add(&windows[all[i].query], all[i].w.lo, all[i].w.hi);
    free(all);
}

void scan_seeds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    int cpu = cpu_level();
    Shape shape = choose_shape(g, q, n, o->k, cpu);
    Seeds seeds = {0};
    SeedCosts costs = {PER_WORD, PER_CANDIDATE, (double)g->letters / max64(shape.step, 1)};
    for (int64_t i = 0; i < n; i++) {
        double cost = INFINITY;
        Cut cut = {0};
        if (shape.step) cut = seeds_cut(&q[i], o->k, shape.letters, shape.step, &costs, &cost);
        if (cut.parts && cost < scan_time(&q[i], g)) seeds_list(&seeds, &q[i], (uint32_t)i, o->k, cut, shape.letters, shape.step);
        else windows_add(&windows[i], 0, g->letters);
    }
    if (seeds.count) {
        Scan c = {.g = g, .q = q, .n = n, .k = o->k, .shape = shape, .table = make_table(&seeds), .filter = word_filter(cpu)};
        int64_t chunk = o->piece ? o->piece : CHUNK;
        c.chunk = (chunk / shape.step / 64 + 1) * 64;
        c.ws = xcalloc((size_t)o->threads, sizeof *c.ws);
        for (int i = 0; i < o->threads; i++) {
            c.ws[i].last = xmalloc((size_t)n * sizeof *c.ws->last);
            c.ws[i].spent = xmalloc((size_t)n * sizeof *c.ws->spent);
        }
        int64_t each = c.chunk * shape.step;
        run_tasks(o->threads, (g->letters + each - 1) / each, do_chunk, &c);
        collect(c.ws, o->threads, windows);
        for (int i = 0; i < o->threads; i++) free(c.ws[i].s), free(c.ws[i].last), free(c.ws[i].spent);
        free(c.ws);
        free(c.table.bits), free(c.table.first), free(c.table.seed);
    }
    free(seeds.s);
}
