/* From windows to hits: exact costs inside the windows, the runs of
 * neighbouring ends, starts, and the right order of both strands.
 *
 * Windows are cut into *slices* of limited length within one record. Slices
 * are worked on in rounds, several threads at once, and handed on in order
 * after each round; so memory stays limited however many hits there are.
 * While the other threads work on a round, the calling one hands on the round
 * before and cuts the next one; so there are two rounds, which take turns. */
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
    int64_t record;
    int64_t from, a, b; /* ends in (a, b], computed from letter `from` on */
    int32_t query;
    /* results, but for `more` */
    int32_t worker;
    int64_t first, count;       /* in the worker's list */
    bool open_left, open_right; /* the run at that side touches the border */
    bool more;                  /* the window goes on behind b */
} Slice;
_Static_assert(sizeof(Slice) == 64, "there are millions of them: one cache line for each");

typedef struct {
    Found *f;
    int64_t count, cap;
} List;

/* Memory of a thread. */
typedef struct {
    List found[2]; /* for each round */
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
    Workspace *ws;
    int number; /* 0 or 1 */
    Slice *slice;
    int64_t *group; /* first slice of each group, and the end */
    int64_t slices, groups, slice_cap, group_cap;
    bool more;  /* another round follows, */
    Slice next; /* and that is its first slice */
} Round;

/* Adds the ends right behind the letters [j, j + n) of the task, whose first letter is `from` in the genome. */
static void add_found(Workspace *w, const Round *r, const CostTask *t, int64_t from, int64_t j, int64_t n) {
    List *list = &w->found[r->number];
    list->f = grow(list->f, &list->cap, list->count + n, sizeof *list->f);
    Found *f = list->f + list->count;
    for (int64_t i = 0; i < n; i++) f[i] = (Found){from + j + i + 1, 0, t->cost[j + i]};
    if (query_has_exact(t->q)) {
        for (int64_t i = 0; i < n; i++) f[i].len = w->len[j + i];
    } else if (!r->o->no_starts) starts_find(&w->starts, t->q, t->text, j, n, t->cost + j, &f->len, sizeof *f / sizeof f->len);
    list->count += n;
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
    s->first = w->found[r->number].count;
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
    s->count = w->found[r->number].count - s->first;
}

/* The hits of a slice that cells_find has worked on. */
static void collect_lane(const Round *r, Slice *s, int lane, int worker) {
    const Cells *c = r->ws[worker].cells;
    List *list = &r->ws[worker].found[r->number];
    const int64_t n = s->b - s->from, skip = s->a - s->from;
    s->worker = worker;
    s->first = list->count;
    s->open_left = s->open_right = false;
    int64_t last = -2, best = -1; /* the hit before, and the place of its run in the list */
    for (int64_t part = 0; part < CELLS_BAND / 64; part++)
        for (uint64_t hits = c->hits[lane][part]; hits; hits &= hits - 1) {
            const int64_t at = part * 64 + __builtin_ctzll(hits), j = cells_end(c, at) - 1;
            if (j < skip || j >= n) continue;
            s->open_left |= j == skip, s->open_right |= j == n - 1;
            const Found f = {s->from + j + 1, cells_length(c, lane, at), cells_cost(c, lane, at)};
            if (r->o->all || j != last + 1) {
                list->f = grow(list->f, &list->cap, list->count + 1, sizeof *list->f);
                best = list->count++, list->f[best] = f;
            } else if (f.cost < list->f[best].cost) list->f[best] = f;
            last = j;
        }
    s->count = list->count - s->first;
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

static void do_group(const Round *r, int64_t task, int worker) {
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
        *out = (Slice){.query = (int32_t)(c->query + best), .record = c->side[best].record, .a = a, .b = b, .more = b < end};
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
    const Genome *g;
    const Query *q;
    const SearchOptions *o;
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
    int64_t n = 0, start = e->g->rec[e->record].start;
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
        e->hits[n++] = (Hit){e->record, e->o->no_starts ? 0 : end - f.len, end, f.cost, s};
    }
    if (n) e->fn(e->ctx, e->pattern, e->hits, n);
    for (int s = 0; s < 2; s++) {
        int64_t left = e->side[s].count - e->side[s].first;
        if (left) memmove(e->side[s].f, e->side[s].f + e->side[s].first, (size_t)left * sizeof(Found));
        e->side[s].first = 0;
        e->side[s].count = left;
    }
}

static void take_slice(Emitter *e, const Round *r, const Slice *s) {
    const Query *q = &e->q[s->query];
    if (q->pattern != e->pattern || s->record != e->record) {
        e->side[0].open = e->side[1].open = false;
        if (e->pattern >= 0) emit(e, INT64_MAX);
        e->pattern = q->pattern;
        e->record = s->record;
    }
    const Found *f = r->ws[s->worker].found[r->number].f + s->first;
    int64_t n = s->count, i = 0;
    Side *side = &e->side[q->strand];
    bool joined = side->open && s->open_left && !e->o->all;
    if (joined && n) { /* one run, cut in two: its best is the better of both */
        if (f[0].cost < side->f[side->count - 1].cost) side->f[side->count - 1] = f[0];
        i = 1;
    }
    side->f = grow(side->f, &side->cap, side->count + n, sizeof(Found));
    if (n > i) memcpy(side->f + side->count, f + i, (size_t)(n - i) * sizeof(Found));
    side->count += n - i;
    side->open = s->open_right && s->more && !e->o->all;
}

/* --- rounds --------------------------------------------------------------- */
typedef struct {
    Cutter cut;
    Emitter emit;
    Round round[2];
    int now; /* the round that is worked on */
    bool any; /* `next` is a slice that belongs to no round yet */
    Slice next;
} Verify;

static void cut_round(Verify *v, Round *r) {
    const int threads = r->o->threads;
    int64_t letters = 0, in_group = GROUP_LETTERS;
    r->slices = r->groups = 0;
    while (v->any && r->slices < (r->o->piece ? 5 : (int64_t)ROUND_SLICES * threads) && letters < (int64_t)ROUND_LETTERS * threads) {
        r->slice = grow(r->slice, &r->slice_cap, r->slices + 1, sizeof *r->slice);
        if (in_group >= GROUP_LETTERS) {
            r->group = grow(r->group, &r->group_cap, r->groups + 2, sizeof *r->group);
            r->group[r->groups++] = r->slices;
            in_group = 0;
        }
        const int64_t n = v->next.b - v->next.from;
        r->slice[r->slices++] = v->next;
        letters += n, in_group += n;
        v->any = next_slice(&v->cut, &v->next);
    }
    if (r->groups) r->group[r->groups] = r->slices;
    r->more = v->any, r->next = v->next;
}

static void hand_on(Verify *v, Round *r) {
    if (!r->slices) return;
    Emitter *e = &v->emit;
    for (int64_t i = 0; i < r->slices; i++) take_slice(e, r, &r->slice[i]);
    for (int i = 0; i < r->o->threads; i++) r->ws[i].found[r->number].count = 0;
    /* what is still to come for this pattern and record lies behind next.a */
    const bool same = r->more && e->q[r->next.query].pattern == e->pattern && r->next.record == e->record;
    if (!same) e->side[0].open = e->side[1].open = false;
    emit(e, same ? r->next.a : INT64_MAX);
    r->slices = 0;
}

static void do_group_now(void *ctx, int64_t task, int worker) {
    const Verify *v = ctx;
    do_group(&v->round[v->now], task, worker);
}

/* What the calling thread does while the others work on a round. */
static void before_and_after(void *ctx) {
    Verify *v = ctx;
    Round *other = &v->round[!v->now];
    hand_on(v, other);
    cut_round(v, other);
}

void verify(const Genome *g, const Query *q, int64_t n, const Windows *windows, const SearchOptions *o, HitFn fn,
            void *ctx) {
    Workspace *ws = xcalloc((size_t)o->threads, sizeof *ws);
    for (int i = 0; i < o->threads; i++) starts_init(&ws[i].starts);
    Verify v = {.cut = {.g = g, .q = q, .windows = windows, .n = n, .k = o->k, .piece = o->piece},
                .emit = {.g = g, .q = q, .o = o, .fn = fn, .ctx = ctx, .pattern = -1}};
    for (int i = 0; i < 2; i++) v.round[i] = (Round){.g = g, .q = q, .o = o, .ws = ws, .number = i};
    v.any = next_slice(&v.cut, &v.next);
    cut_round(&v, &v.round[0]);
    while (v.round[v.now].slices) {
        Round *r = &v.round[v.now], *other = &v.round[!v.now];
        run_tasks_beside(o->threads, r->groups, do_group_now, o->threads > 1 && (v.any || other->slices) ? before_and_after : NULL, &v);
        if (o->threads > 1) v.now = !v.now;
        else hand_on(&v, r), cut_round(&v, r); /* one round stays in the cache */
    }
    hand_on(&v, &v.round[!v.now]);
    for (int i = 0; i < o->threads; i++) {
        for (int j = 0; j < 2; j++) xfree(ws[i].found[j].f);
        xfree(ws[i].code);
        xfree(ws[i].cost);
        xfree(ws[i].len);
        xfree(ws[i].cells_memory);
        starts_free(&ws[i].starts);
    }
    xfree(ws);
    for (int i = 0; i < 2; i++) xfree(v.round[i].slice), xfree(v.round[i].group);
    for (int s = 0; s < 2; s++) xfree(v.emit.side[s].f);
    xfree(v.emit.hits);
}
