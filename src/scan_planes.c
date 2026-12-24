/* The scan method "planes": the distance table of every query for the whole genome, 128 to 512 pieces of it at once
 * (planes.h). It works for every query and number of errors, like "lanes", and takes a time that depends only
 * on the letters of the query.
 *
 * A task is a piece of the genome, cut into one part per lane, and some of the queries. Each lane also reads the
 * m + k letters before its part. */
#include "check.h"
#include "planes.h"
#include "scan.h"
#include "util.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { LANE = 2048, /* letters per lane, more for long queries, so that the text turned around stays in the second cache */
       MOST_LETTERS = 1 << 14 /* of a query, so that a thread needs less than 40 MB */ };

/* Memory of a thread. */
typedef struct {
    char *memory, *text, *hit, *work; /* the last three point into the first */
    uint32_t *group;
    int64_t group_cap;
    Survivors found;
} Workspace;

typedef struct {
    int level;        /* the instructions, like cpu_level(), but perhaps lower */
    int lanes, bytes; /* per vector */
    int64_t lane, before; /* letters per lane, and those before it */
    int64_t columns;      /* room for both */
    int64_t pieces;       /* of the genome */
} Layout;

typedef struct {
    const Genome *g;
    const Query *q;
    Layout y;
    int64_t n, k;
    int64_t together; /* queries per task */
    int64_t need; /* bytes for planes_find */
    Workspace *ws; /* one per thread */
} Scan;

static int64_t round_up(int64_t x, int64_t to) { return (x + to - 1) / to * to; }

static Layout layout_for(const Genome *g, int64_t most_before, int64_t piece, int level) {
    Layout y = {.level = level, .bytes = planes_bytes(level), .lanes = 8 * planes_bytes(level), .before = most_before};
    /* a short genome gets shorter lanes, so that all are used */
    y.lane = round_up(piece ? piece : min64(max64(LANE, 8 * y.before), g->letters / y.lanes + 1), PLANES_GROUP);
    y.columns = round_up(y.before + y.lane, planes_unit(level));
    y.pieces = (g->letters + y.lanes * y.lane - 1) / (y.lanes * y.lane);
    return y;
}

/* --- how long it takes ---------------------------------------------------- */
/* Nanoseconds for each letter in a lane, by the bytes of a vector (16, 32, 64): turning it around, loading it in a genome larger than
 * the caches, for a query, and for each row of it. */
static const double TURN[3] = {.05, .033, .029}, LOAD = .02, ALWAYS[3] = {.061, .0275, .016}, ROW[3] = {.0071, .00363, .002}, FIXED = 1500;
static int width_of(int bytes) { return bytes / 32; }

static double turn_time(const Genome *g, const Layout *y) {
    enum { CACHED = 1 << 22 };
    return (double)(y->pieces * y->lanes * y->columns) * (TURN[width_of(y->bytes)] + (g->letters > CACHED ? LOAD : 0));
}

static double query_time(const Layout *y, int64_t m, int64_t k) {
    /* which rows can have a low cost in one of the lanes; measured */
    const double rows = fmin((double)m, 32 + 2.5 * (double)k), letters = (double)(y->pieces * y->lanes * (y->before + y->lane));
    return letters * (ALWAYS[width_of(y->bytes)] + rows * ROW[width_of(y->bytes)]);
}

/* For queries of up to m letters. In a short genome most letters of 512 lanes would be those before the lanes. */
static Layout layout(const Genome *g, int64_t m, int64_t k, int64_t piece) {
    enum { SHORT = 1 << 19 };
    const int64_t most_before = round_up(m + k, PLANES_GROUP); /* the letters that have to be read before a hit can be complete */
    int level = cpu_level();
    Layout best = layout_for(g, most_before, piece, level);
    if (g->letters > SHORT || piece) return best;
    double time = turn_time(g, &best) + query_time(&best, m, k);
    for (level = min64(level, 3) - 1; level >= 0; level--) {
        const Layout y = layout_for(g, most_before, 0, level);
        const double now = turn_time(g, &y) + query_time(&y, m, k);
        if (y.bytes < best.bytes && now < time) time = now, best = y;
    }
    return best;
}

double scan_planes_turn_time(const Genome *g, const Query *q, int64_t k) {
    const Layout y = layout(g, q->m, k, 0);
    return turn_time(g, &y);
}

double scan_planes_time(const Genome *g, const Query *q, int64_t k) {
    const Layout y = layout(g, q->m, k, 0);
    return FIXED + turn_time(g, &y) + query_time(&y, q->m, k);
}

double scan_planes_least(void) { return FIXED + 1000; }

/* --- the scan ------------------------------------------------------------- */
/* Calls the code for each lane and group with a hit; hit has a vector for each group, with a bit for each lane. */
#define FOR_HITS(code)                                                        \
    for (int64_t group = 0; group < groups; group++)                          \
        for (int w = 0; w < words; w++)                                       \
            for (uint64_t x = hit[group * words + w]; x; x &= x - 1) {        \
                const int lane = 64 * w + __builtin_ctzll(x);                 \
                code;                                                         \
            }

/* Turns the hits into survivors, lane by lane. The text of a lane begins at first + lane * apart. */
static void collect(const Scan *c, Workspace *own, uint32_t query, const uint64_t *hit, int64_t groups, int64_t first) {
    const int words = c->y.bytes / 8;
    uint64_t any = 0;
    for (int64_t i = 0; i < groups * words; i++) any |= hit[i];
    if (!any) return;
    int64_t at[8 * PLANES_MOST_BYTES + 1] = {0}; /* where the groups of each lane begin in the list */
    FOR_HITS(at[lane + 1]++)
    for (int i = 0; i < c->y.lanes; i++) at[i + 1] += at[i];
    own->group = grow(own->group, &own->group_cap, at[c->y.lanes], sizeof *own->group);
    FOR_HITS(own->group[at[lane]++] = (uint32_t)group)
    const int64_t most = c->q[query].m + c->k;
    int64_t i = 0;
    for (int lane = 0; lane < c->y.lanes; lane++)
        for (; i < at[lane]; i++) { /* the hit ends in the group that begins here */
            const int64_t from = first + lane * c->y.lane + own->group[i] * (int64_t)PLANES_GROUP;
            if (from < c->g->letters) survivors_add(&own->found, query, max64(from + 1 - most, 0), min64(from + PLANES_GROUP, c->g->letters));
        }
}

static void make_room(const Scan *c, Workspace *w) {
    if (w->memory) return;
    const Layout *y = &c->y;
    const int64_t text = 2 * y->columns * y->bytes, hit = (y->before + y->lane) / PLANES_GROUP * y->bytes;
    w->memory = xmalloc((size_t)(text + hit + c->need + PLANES_ALIGN));
    w->text = w->memory + (PLANES_ALIGN - (uintptr_t)w->memory % PLANES_ALIGN) % PLANES_ALIGN;
    w->hit = w->text + text, w->work = w->hit + hit;
}

/* Loads the letters into the caches, from the first to the last: turning them around reads a bit here and a bit there, which
 * the processor does not foresee. */
static void fetch(const Genome *g, int64_t from, int64_t to) {
    enum { LINE = 64 };
    const uint8_t *p = g->packed + max64(from, 0) / 4, *end = g->packed + min64(to, g->letters) / 4;
    uint8_t all = 0;
    for (; p < end; p += LINE) {
        __builtin_prefetch(p + 2048);
        all |= *(const volatile uint8_t *)p;
    }
    (void)all;
}

static void do_task(void *ctx, int64_t task, int worker) {
    const Scan *c = ctx;
    const Layout *y = &c->y;
    Workspace *w = &c->ws[worker];
    const int64_t parts = (c->n + c->together - 1) / c->together, start = task / parts * y->lanes * y->lane, begin = task % parts * c->together;
    make_room(c, w);
    fetch(c->g, start - y->before, start + y->lanes * y->lane);
    planes_turn(c->g, start - y->before, y->lane, y->columns, w->text, c->y.level);
    for (int64_t i = begin; i < min64(begin + c->together, c->n); i++) {
        const int64_t own = round_up(c->q[i].m + c->k, PLANES_GROUP); /* fewer than those of the longest */
        planes_find(&c->q[i], c->k, w->text, y->before - own, y->before + y->lane, w->hit, w->work, c->y.level);
        collect(c, w, (uint32_t)i, (const uint64_t *)(const void *)(w->hit + own / PLANES_GROUP * y->bytes), y->lane / PLANES_GROUP, start);
    }
}

/* How many queries share a text that is turned around: usually PLANES_TOGETHER, but fewer where a short genome has only a few
 * pieces, too few for the threads. Then the text is turned around more often, for at most half of the time. */
static int64_t queries_together(const Genome *g, const Layout *y, int64_t n, int64_t m, int64_t k, int threads) {
    enum { WORTH = 400000 /* nanoseconds: starting a thread takes a quarter of that */ };
    const double turn = turn_time(g, y), each = query_time(y, m, k);
    if (threads == 1 || turn + each * (double)n < WORTH) return PLANES_TOGETHER; /* also for an empty genome */
    const int64_t tasks = 2 * (int64_t)threads, parts = (tasks + y->pieces - 1) / y->pieces;
    return min64(PLANES_TOGETHER, max64(n / parts, (int64_t)ceil(turn / each)));
}

bool scan_planes_can(const Query *q) { return q->m <= MOST_LETTERS; }

void scan_planes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    int64_t most = 0;
    for (int64_t i = 0; i < n; i++) {
        most = max64(most, q[i].m);
        if (scan_planes_can(&q[i])) continue;
        scan_lanes(g, q, n, o, windows);
        return;
    }
    Scan c = {.g = g, .q = q, .n = n, .k = o->k, .y = layout(g, most, o->k, o->piece)};
    for (int64_t i = 0; i < n; i++) c.need = max64(c.need, planes_memory(&q[i], c.y.level));
    c.together = queries_together(g, &c.y, n, most, o->k, o->threads);
    c.ws = xcalloc((size_t)o->threads, sizeof *c.ws);
    run_tasks(o->threads, c.y.pieces * ((n + c.together - 1) / c.together), do_task, &c);
    trace("scanned");
    Survivors *found = xmalloc((size_t)o->threads * sizeof *found);
    for (int i = 0; i < o->threads; i++) {
        found[i] = c.ws[i].found;
        xfree(c.ws[i].memory), xfree(c.ws[i].group);
    }
    survivors_collect(found, o->threads, windows);
    xfree(found);
    xfree(c.ws);
}
