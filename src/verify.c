/* From windows to hits: exact costs inside the windows, the runs of
 * neighbouring ends, starts, and the right order of both strands.
 *
 * Windows are cut into *slices* of limited length within one record. Slices
 * are worked on in rounds, several threads at once, and handed on in order
 * after each round; so memory stays limited however many hits there are. */
#include "anchors.h"
#include "cells.h"
#include "costs.h"
#include "search.h"
#include "starts.h"
#include "util.h"
#include "wave.h"
#include <stdlib.h>
#include <string.h>

enum {
    SLICE = 1 << 18,         /* letters; more for very long patterns */
    ROUND_LETTERS = 1 << 24, /* per round and thread */
    ROUND_SLICES = 1 << 14,  /* per round and thread, so that their list stays in the second cache */
    AHEAD = 24,              /* slices whose letters are fetched ahead */
    GROUP_LETTERS = 1 << 16, /* small slices are given out in groups */
};

typedef struct {
    int64_t end;
    int32_t len, cost;
} Found;

typedef struct {
    int64_t query, record;
    int64_t from, a, b; /* ends in (a, b], computed from letter `from` on */
    bool more;          /* the window goes on behind b */
    /* results */
    int worker;
    int64_t first, count;           /* in the worker's list */
    bool open_left, open_right;     /* the run at that side touches the border */
} Slice;

typedef struct {
    Found *f;
    int64_t count, cap;
    uint8_t *code;
    int32_t *cost;
    int32_t *len; /* with exact letters: the lengths that belong to the costs */
    int64_t code_cap, cost_cap, len_cap;
    Starts starts;
    void *cells_memory; /* NULL until it is needed */
    Cells *cells; /* in it */
} Workspace;

typedef struct {
    const Genome *g;
    const Query *q;
    const SearchOptions *o;
    Slice *slice;
    int64_t *group; /* first slice of each group, and the end */
    Workspace *ws;
} Round;

/* Adds the ends right behind the letters [j, j + n) of the task, whose first letter is `from` in the genome. */
static void add_found(Workspace *w, const Round *r, const CostTask *t, int64_t from, int64_t j, int64_t n) {
    w->f = grow(w->f, &w->cap, w->count + n, sizeof *w->f);
    Found *f = w->f + w->count;
    for (int64_t i = 0; i < n; i++) f[i] = (Found){from + j + i + 1, 0, t->cost[j + i]};
    if (query_has_exact(t->q)) {
        for (int64_t i = 0; i < n; i++) f[i].len = w->len[j + i];
    } else if (!r->o->no_starts) starts_find(&w->starts, t->q, t->text, j, n, t->cost + j, &f->len, sizeof *f / sizeof f->len);
    w->count += n;
}

/* The hits of a slice, whose costs have been computed. */
static void collect(const Round *r, Slice *s, const CostTask *t, int worker) {
    Workspace *w = &r->ws[worker];
    const int32_t *cost = t->cost;
    int64_t n = t->any ? t->n : 0, skip = s->a - s->from, k = r->o->k;
    if (n && query_has_exact(t->q)) {
        w->len = grow(w->len, &w->len_cap, n, sizeof *w->len);
        starts_apply_exact(&w->starts, t->q, t->text, skip, n, k, t->cost, w->len);
    }
    s->worker = worker;
    s->first = w->count;
    s->open_left = n > skip && cost[skip] <= k;
    s->open_right = n > skip && cost[n - 1] <= k;
    for (int64_t j = skip; j < n; j++) {
        if (cost[j] > k) continue;
        int64_t first = j, best = j;
        for (; j < n && cost[j] <= k; j++)
            if (cost[j] < cost[best]) best = j;
        if (r->o->all) add_found(w, r, t, s->from, first, j - first);
        else add_found(w, r, t, s->from, best, 1);
    }
    s->count = w->count - s->first;
}

/* The hits of a slice that cells_find has worked on. */
static void collect_lane(const Round *r, Slice *s, int lane, int worker) {
    Workspace *w = &r->ws[worker];
    const Cells *c = w->cells;
    const int64_t n = s->b - s->from, skip = s->a - s->from;
    s->worker = worker;
    s->first = w->count;
    s->open_left = s->open_right = false;
    int64_t last = -2, best = -1; /* the hit before, and the place of its run in the list */
    for (int64_t part = 0; part < CELLS_BAND / 64; part++)
        for (uint64_t hits = c->hits[lane][part]; hits; hits &= hits - 1) {
            const int64_t at = part * 64 + __builtin_ctzll(hits), j = cells_end(c, at) - 1;
            if (j < skip || j >= n) continue;
            s->open_left |= j == skip, s->open_right |= j == n - 1;
            const Found f = {s->from + j + 1, cells_length(c, lane, at), cells_cost(c, lane, at)};
            if (r->o->all || j != last + 1) {
                w->f = grow(w->f, &w->cap, w->count + 1, sizeof *w->f);
                best = w->count++, w->f[best] = f;
            } else if (f.cost < w->f[best].cost) w->f[best] = f;
            last = j;
        }
    s->count = w->count - s->first;
}

enum { SMALL = 256 };

/* Whether the exact letters of the query stand anywhere where they have to for a hit in this slice; only looked at if it is small. */
static bool exact_possible(const Round *r, const Slice *s) {
    const Query *q = &r->q[s->query];
    if (!query_has_exact(q) || s->b - s->from > SMALL) return true;
    bool right = q->anchor.right;
    return anchor_near(&q->anchor, r->g->packed, r->g->letters, right ? s->a + 1 - q->exact_end : s->from + q->exact_start, right ? s->b - q->exact_end + 1 : s->b);
}

static void do_slice(const Round *r, Slice *s, int worker) {
    Workspace *w = &r->ws[worker];
    int64_t n = s->b - s->from;
    CostTask t = {.q = &r->q[s->query], .n = n};
    if (!exact_possible(r, s) || costs_hopeless(t.q, r->g, s->from, n, r->o->k, w->starts.level)) {
        collect(r, s, &t, worker);
        return;
    }
    w->code = grow(w->code, &w->code_cap, n + STARTS_PAD, 1);
    w->cost = grow(w->cost, &w->cost_cap, n, sizeof *w->cost);
    genome_codes(r->g, s->from, n, w->code);
    if (t.q->exact_end && t.q->words == 1 && n <= SMALL && w->starts.level) {
        /* so few ends have the exact letters that starts_apply_exact alone is faster: any cost up to k makes it look */
        for (int64_t i = 0; i < n; i++) w->cost[i] = i + 1 < t.q->m - r->o->k ? (int32_t)r->o->k + 1 : 0;
    } else if (wave_fits(t.q, w->starts.level)) wave_costs(t.q, w->code, n, r->o->k, w->cost, w->starts.level);
    else query_costs(t.q, w->code, n, r->o->k, w->cost);
    t.text = w->code, t.cost = w->cost, t.any = true;
    collect(r, s, &t, worker);
}

/* Several small slices, whose costs are computed at once. */
static void do_slices(const Round *r, Slice *const *s, int n, int worker) {
    if (n <= r->q[s[0]->query].words + (r->ws[worker].starts.level > 2 ? 0 : 2)) { /* too few to fill the lanes */
        for (int i = 0; i < n; i++) do_slice(r, s[i], worker);
        return;
    }
    enum { EACH = COSTS_MOST_LETTERS + STARTS_PAD };
    Workspace *w = &r->ws[worker];
    w->code = grow(w->code, &w->code_cap, COSTS_LANES * EACH, 1);
    w->cost = grow(w->cost, &w->cost_cap, COSTS_LANES * EACH, sizeof *w->cost);
    CostTask t[COSTS_LANES];
    for (int i = 0; i < n; i++) {
        t[i] = (CostTask){&r->q[s[i]->query], w->code + i * EACH, s[i]->b - s[i]->from, w->cost + i * EACH, false};
        genome_codes(r->g, s[i]->from, t[i].n, w->code + i * EACH);
    }
    costs_find(t, n, r->o->k, w->starts.level);
    for (int i = 0; i < n; i++) collect(r, s[i], &t[i], worker);
}

/* Several small slices of queries of the same length, a lane for each. */
static void do_lanes(const Round *r, Slice *const *s, int n, int worker) {
    Workspace *w = &r->ws[worker];
    if (!w->cells) {
        w->cells_memory = xcalloc(1, sizeof(Cells) + 64);
        w->cells = (Cells *)(void *)((char *)w->cells_memory + (64 - (uintptr_t)w->cells_memory % 64));
    }
    CellTask t[CELLS_LANES] = {{0}};
    for (int i = 0; i < n; i++) t[i] = (CellTask){&r->q[s[i]->query], s[i]->from, s[i]->b - s[i]->from};
    cells_find(w->cells, r->g, t, r->o->k, w->starts.level);
    for (int i = 0; i < n; i++) collect_lane(r, s[i], i, worker);
}

/* Small slices of queries of the same length that wait until all lanes are full. */
typedef struct {
    Slice *slice[CELLS_LANES];
    int count;
    int64_t m, longest; /* letters of their queries, and the most of a slice */
} Waiting;

static void do_waiting(const Round *r, Waiting *x, int worker) {
    if (!x->count) return;
    const Workspace *w = &r->ws[worker];
    /* nanoseconds one by one, and all together; memory is slow at first */
    if (x->count * (150 + 14 * (double)x->longest) >= cells_time(x->m, x->longest, r->o->k, w->starts.level) + (w->cells ? 0 : 5000)) do_lanes(r, x->slice, x->count, worker);
    else
        for (int i = 0; i < x->count; i++) do_slice(r, x->slice[i], worker);
    *x = (Waiting){0};
}

static void do_group(void *ctx, int64_t task, int worker) {
    const Round *r = ctx;
    const int level = r->ws[worker].starts.level, lanes = cells_lanes(level);
    const int64_t k = r->o->k;
    Slice *wait[COSTS_LANES];
    int waiting = 0;
    Waiting usual = {0}, wide = {0}; /* a wide window makes all lanes slow */
    for (int64_t i = r->group[task]; i < r->group[task + 1]; i++) {
        Slice *s = &r->slice[i];
        const Query *q = &r->q[s->query];
        const int64_t n = s->b - s->from;
        if (i + AHEAD < r->group[task + 1]) __builtin_prefetch(r->g->packed + r->slice[i + AHEAD].from / 4);
        if (lanes && cells_fit(q, n, k)) {
            if (costs_hopeless(q, r->g, s->from, n, k, level)) {
                collect(r, s, &(CostTask){.q = q, .n = n}, worker);
                continue;
            }
            Waiting *x = n <= q->m + 2 * k ? &usual : &wide;
            if (x->count == lanes || q->m != x->m) do_waiting(r, x, worker);
            x->m = q->m, x->longest = max64(x->longest, n);
            x->slice[x->count++] = s;
        } else if (costs_together(q, n, level)) {
            if (waiting == COSTS_LANES || (waiting && r->q[wait[0]->query].words != q->words)) do_slices(r, wait, waiting, worker), waiting = 0;
            wait[waiting++] = s;
        } else do_slice(r, s, worker);
    }
    if (waiting) do_slices(r, wait, waiting, worker);
    do_waiting(r, &usual, worker);
    do_waiting(r, &wide, worker);
}

/* --- cutting -------------------------------------------------------------- */
/* Walks through the slices of all queries: by pattern, record and position,
 * with both strands side by side. */
typedef struct {
    const Genome *g;
    const Query *q;
    const Windows *windows;
    int64_t n, k, piece;
    int64_t query; /* the + (or only) strand of the current pattern */
    struct {
        int64_t window, at, record; /* next window, position reached in it, its record */
    } side[2];
} Cutter;

static int sides(const Cutter *c) { return c->query + 1 < c->n && c->q[c->query + 1].strand ? 2 : 1; }

/* Where side s goes on; false at its end. */
static bool settle(Cutter *c, int s) {
    const Windows *ws = &c->windows[c->query + s];
    while (c->side[s].window < ws->count) {
        const Window *w = &ws->w[c->side[s].window];
        int64_t at = max64(c->side[s].at, max64(w->lo, 0));
        if (at < min64(w->hi, c->g->letters)) {
            const Record *r = &c->g->rec[c->side[s].record];
            if (at < r->start || at >= r->start + r->len) c->side[s].record = genome_record_at(c->g, at);
            c->side[s].at = at;
            return true;
        }
        c->side[s].window++;
    }
    return false;
}

static bool next_slice(Cutter *c, Slice *out) {
    for (; c->query < c->n; c->query += sides(c), memset(c->side, 0, sizeof c->side)) {
        int best = -1;
        for (int s = 0; s < sides(c); s++)
            if (settle(c, s) && (best < 0 || c->side[s].at < c->side[best].at)) best = s;
        if (best < 0) continue;
        const Query *q = &c->q[c->query + best];
        const Window *w = &c->windows[c->query + best].w[c->side[best].window];
        const Record *r = &c->g->rec[c->side[best].record];
        int64_t a = c->side[best].at, begin = max64(w->lo, r->start), end = min64(w->hi, r->start + r->len);
        int64_t b = min64(end, a + (c->piece ? c->piece : max64(SLICE, 8 * (q->m + c->k))));
        *out = (Slice){.query = c->query + best, .record = c->side[best].record, .a = a, .b = b, .more = b < end};
        out->from = max64(begin, a - q->m - c->k);
        c->side[best].at = b;
        return true;
    }
    return false;
}

/* --- handing on ----------------------------------------------------------- */
typedef struct {
    Found *f; /* f[first..count) still has to be handed on */
    int64_t first, count, cap;
    bool open; /* the last run may go on in the next slice */
} Side;

typedef struct {
    const Round *r;
    HitFn fn;
    void *ctx;
    int64_t pattern, record;
    Side side[2];
    Hit *hits;
    int64_t hits_cap;
} Emitter;

/* Hands on what is complete: ends up to `limit`. */
static void emit(Emitter *e, int64_t limit) {
    int64_t last[2];
    for (int s = 0; s < 2; s++) {
        last[s] = e->side[s].count;
        if (e->side[s].open && last[s] > e->side[s].first) limit = min64(limit, e->side[s].f[--last[s]].end - 1);
    }
    int64_t n = 0, start = e->r->g->rec[e->record].start;
    for (;;) {
        int s = -1;
        for (int i = 0; i < 2; i++)
            if (e->side[i].first < last[i] && e->side[i].f[e->side[i].first].end <= limit &&
                (s < 0 || e->side[i].f[e->side[i].first].end < e->side[s].f[e->side[s].first].end))
                s = i;
        if (s < 0) break;
        Found f = e->side[s].f[e->side[s].first++];
        e->hits = grow(e->hits, &e->hits_cap, n + 1, sizeof *e->hits);
        int64_t end = f.end - start;
        e->hits[n++] = (Hit){e->record, e->r->o->no_starts ? 0 : end - f.len, end, f.cost, s};
    }
    if (n) e->fn(e->ctx, e->pattern, e->hits, n);
    for (int s = 0; s < 2; s++) {
        int64_t left = e->side[s].count - e->side[s].first;
        if (left) memmove(e->side[s].f, e->side[s].f + e->side[s].first, (size_t)left * sizeof(Found));
        e->side[s].first = 0;
        e->side[s].count = left;
    }
}

static void take_slice(Emitter *e, const Slice *s) {
    const Query *q = &e->r->q[s->query];
    if (q->pattern != e->pattern || s->record != e->record) {
        e->side[0].open = e->side[1].open = false;
        if (e->pattern >= 0) emit(e, INT64_MAX);
        e->pattern = q->pattern;
        e->record = s->record;
    }
    const Found *f = e->r->ws[s->worker].f + s->first;
    int64_t n = s->count, i = 0;
    Side *side = &e->side[q->strand];
    bool joined = side->open && s->open_left && !e->r->o->all;
    if (joined && n) { /* one run, cut in two: its best is the better of both */
        if (f[0].cost < side->f[side->count - 1].cost) side->f[side->count - 1] = f[0];
        i = 1;
    }
    side->f = grow(side->f, &side->cap, side->count + n, sizeof(Found));
    if (n > i) memcpy(side->f + side->count, f + i, (size_t)(n - i) * sizeof(Found));
    side->count += n - i;
    side->open = s->open_right && s->more && !e->r->o->all;
}

void verify(const Genome *g, const Query *q, int64_t n, const Windows *windows, const SearchOptions *o, HitFn fn,
            void *ctx) {
    Cutter cut = {.g = g, .q = q, .windows = windows, .n = n, .k = o->k, .piece = o->piece};
    Round r = {.g = g, .q = q, .o = o, .ws = xcalloc((size_t)o->threads, sizeof *r.ws)};
    for (int i = 0; i < o->threads; i++) starts_init(&r.ws[i].starts);
    Emitter e = {.r = &r, .fn = fn, .ctx = ctx, .pattern = -1};
    int64_t slice_cap = 0, group_cap = 0;
    Slice next;
    bool any = next_slice(&cut, &next);
    while (any) {
        int64_t slices = 0, groups = 0, letters = 0, in_group = GROUP_LETTERS;
        while (any && slices < (o->piece ? 5 : (int64_t)ROUND_SLICES * o->threads) && letters < (int64_t)ROUND_LETTERS * o->threads) {
            r.slice = grow(r.slice, &slice_cap, slices + 1, sizeof *r.slice);
            if (in_group >= GROUP_LETTERS) {
                r.group = grow(r.group, &group_cap, groups + 2, sizeof *r.group);
                r.group[groups++] = slices;
                in_group = 0;
            }
            r.slice[slices++] = next;
            letters += next.b - next.from;
            in_group += next.b - next.from;
            any = next_slice(&cut, &next);
        }
        r.group[groups] = slices;
        run_tasks(o->threads, groups, do_group, &r);
        for (int64_t i = 0; i < slices; i++) take_slice(&e, &r.slice[i]);
        for (int i = 0; i < o->threads; i++) r.ws[i].count = 0;
        /* what is still to come for this pattern and record lies behind next.a */
        bool same = any && q[next.query].pattern == e.pattern && next.record == e.record;
        if (!same) e.side[0].open = e.side[1].open = false;
        emit(&e, same ? next.a : INT64_MAX);
    }
    for (int i = 0; i < o->threads; i++) {
        xfree(r.ws[i].f);
        xfree(r.ws[i].code);
        xfree(r.ws[i].cost);
        xfree(r.ws[i].len);
        xfree(r.ws[i].cells_memory);
        starts_free(&r.ws[i].starts);
    }
    xfree(r.ws);
    xfree(r.slice);
    xfree(r.group);
    xfree(e.side[0].f);
    xfree(e.side[1].f);
    xfree(e.hits);
}
