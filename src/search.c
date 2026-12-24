/* Chooses the scan method and runs both steps for batches of patterns. */
#include "search.h"
#include "scan.h"
#include "util.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

void windows_add(Windows *ws, int64_t lo, int64_t hi) {
    if (ws->count && lo <= ws->w[ws->count - 1].hi) {
        ws->w[ws->count - 1].hi = max64(ws->w[ws->count - 1].hi, hi);
        return;
    }
    ws->w = grow(ws->w, &ws->cap, ws->count + 1, sizeof *ws->w);
    ws->w[ws->count++] = (Window){lo, hi};
}

/* The scan method "myers64": everything is a window, verify.c does the whole work. */
static void find_all(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    (void)q, (void)o;
    for (int64_t i = 0; i < n; i++) windows_add(&windows[i], 0, g->letters);
}

/* Nanoseconds: before that the other methods are not even ready to begin. With
 * many errors there are many ways to cut the queries, and choosing takes longer. */
static double ready_after(int64_t k) { return 25000 + 500 * (double)min64(k, 200); }

static void scan_all_letters(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    scan_letters(g, q, n, NULL, o, windows);
}

/* The scan that should be fastest for these queries. */
static Chosen fastest(const Genome *g, const Query *q, int64_t n, int64_t k) {
    double nibbles, triples;
    Chosen best = {.find = scan_all_letters, .time = scan_letters_times(g, q, n, k)};
    if (best.time < ready_after(k)) return best;
    scan_few_times(g, q, n, k, best.time, &nibbles, &triples);
    if (fmin(nibbles, triples) < best.time) best = (Chosen){.find = triples < nibbles ? scan_triples : scan_nibbles, .time = fmin(nibbles, triples)};
    double bounds = scan_bounds_time(g, q, n, k);
    if (bounds < best.time) best = (Chosen){.find = scan_bounds, .time = bounds};
    Shape shape;
    double seeds = scan_seeds_time(g, q, n, k, best.time, &shape);
    return seeds < best.time ? (Chosen){scan_seeds, seeds, shape} : best;
}

static void find_with(Chosen c, const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    SearchOptions known = *o;
    trace("%.3f ms expected", c.time / 1e6);
    known.words.known = c.find == scan_seeds, known.words.letters = c.shape.letters, known.words.step = c.shape.step, known.words.anchored = c.shape.anchored;
    c.find(g, q, n, &known, windows);
}

static void find_fastest(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    find_with(fastest(g, q, n, o->k), g, q, n, o, windows);
}

typedef struct {
    const char *name;
    FindFn find;
} Method;
/* The first one is the default. */
static const Method scans[] = {{"auto", find_fastest}, {"seeds", scan_seeds}, {"triples", scan_triples}, {"nibbles", scan_nibbles}, {"lanes", scan_lanes}, {"planes", scan_planes}, {"bounds", scan_bounds}, {"myers64", find_all}, {NULL, NULL}};
static const Method indexes[] = {{"words", NULL}, {"none", NULL}, {"always", NULL}, {NULL, NULL}};

/* The method that the environment variable names, else the first one. */
static const Method *choose(const char *variable, const Method *m) {
    const char *want = setting(variable);
    if (!want || !*want) return m;
    char names[256] = "";
    for (; m->name; m++) {
        if (!strcmp(want, m->name)) return m;
        strcat(strcat(names, *names ? ", " : ""), m->name);
    }
    fail("%s=%s is unknown; it can be: %s", variable, want, names);
    return NULL;
}

/* For INDEX=always: the index is used wherever it can be, for tests. */
static Chosen endless(const Genome *g, const Query *q, int64_t n, int64_t k) {
    (void)g, (void)q, (void)n, (void)k;
    return (Chosen){.time = INFINITY};
}

/* With the index what is faster that way, and the rest with a scan. */
static void find_windows(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, ChooseFn choose_scan, FindFn scan,
                         Windows *windows) {
    if (!choose_scan || !g->index.step) {
        scan(g, q, n, o, windows);
        return;
    }
    bool *found = xcalloc((size_t)n, sizeof *found);
    Chosen chosen = {0};
    find_with_index(g, q, n, o, choose_scan, windows, found, &chosen);
    Query *rest = xmalloc((size_t)n * sizeof *rest);
    Windows *more = xcalloc((size_t)n, sizeof *more);
    int64_t left = 0;
    for (int64_t i = 0; i < n; i++)
        if (!found[i]) rest[left++] = q[i];
    if (left == n && chosen.find && scan == find_fastest) find_with(chosen, g, q, n, o, more);
    else if (left) scan(g, rest, left, o, more);
    left = 0;
    for (int64_t i = 0; i < n; i++)
        if (!found[i]) windows[i] = more[left++];
    xfree(found), xfree(rest), xfree(more);
}

bool search(const Genome *g, const Patterns *ps, const SearchOptions *o, HitFn fn, void *ctx) {
    enum { BATCH = 1024 };
    const Method *scan = choose("MINIDNA_SCAN", scans), *index = choose("MINIDNA_INDEX", indexes);
    if (!scan || !index) return false;
    const ChooseFn choose_scan = index == indexes ? fastest : index == indexes + 2 ? endless : NULL;
    int strands = o->forward_only ? 1 : 2;
    int64_t most = min64(BATCH, ps->count) * 2;
    Query *q = xmalloc((size_t)most * sizeof *q);
    Windows *windows = xmalloc((size_t)most * sizeof *windows);
    for (int64_t from = 0; from < ps->count; from += BATCH) {
        int64_t n = 0;
        for (int64_t i = from; i < min64(from + BATCH, ps->count); i++)
            for (int s = 0; s < strands; s++, n++) query_make(&q[n], &ps->p[i], i, s), query_exact(&q[n], o->exact_start, o->exact_end);
        memset(windows, 0, (size_t)n * sizeof *windows);
        trace("%lld queries", (long long)n);
        find_windows(g, q, n, o, choose_scan, scan->find, windows);
        trace("windows found");
        verify(g, q, n, windows, o, fn, ctx);
        trace("windows verified");
        for (int64_t i = 0; i < n; i++) {
            query_free(&q[i]);
            xfree(windows[i].w);
        }
    }
    xfree(q);
    xfree(windows);
    return true;
}
