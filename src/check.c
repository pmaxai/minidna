/* See check.h. */
#include "check.h"
#include "rows.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

void checker_init(Checker *c, const Genome *g, const Query *q, int64_t n, int64_t k, const Seeds *seeds) {
    *c = (Checker){.g = g, .q = q, .n = n, .k = k, .level = cpu_level(), .seeds = seeds};
    c->last = xmalloc((size_t)n * sizeof *c->last);
    c->spent = xmalloc((size_t)n * sizeof *c->spent);
}

void checker_begin(Checker *c, int64_t from, int64_t to) {
    c->from = from;
    c->to = to;
    memset(c->last, -1, (size_t)c->n * sizeof *c->last);
    memset(c->spent, 0, (size_t)c->n * sizeof *c->spent);
}

/* Whether the letters of an exact part stand around its word: as many as one load gives. */
static bool exact_part_there(const Query *q, const PartInfo *p, SeedRef s, const uint8_t *packed, int64_t pos) {
    int64_t left = min64(s.offset, SEED_MOST_EXACT - s.letters), len = min64(SEED_MOST_EXACT, p->exact - s.offset + left);
    if (pos < left) return false;
    return !((genome_letters29(packed, pos - left) ^ genome_letters29(q->packed, p->start + s.offset - left)) << (64 - 2 * len));
}

/* --- survivors ------------------------------------------------------------ */
static void survivors_push(Survivors *s, uint32_t query, Window w) {
    s->s = grow(s->s, &s->cap, s->count + 1, sizeof *s->s);
    s->s[s->count++] = (Survivor){query, w};
}

void survivors_add(Survivors *s, uint32_t query, int64_t lo, int64_t hi) {
    Survivor *last = s->count ? &s->s[s->count - 1] : NULL;
    if (last && last->query == query && lo <= last->w.hi && hi >= last->w.lo)
        last->w = (Window){min64(lo, last->w.lo), max64(hi, last->w.hi)};
    else survivors_push(s, query, (Window){lo, hi});
}

static Window place(const Checker *c, const Candidate *x, const Query *q) {
    const PartInfo *s = &c->seeds->part[x->seed.ref.part];
    int64_t start = x->pos - x->seed.ref.offset - s->start, before = s->before == ALL_ERRORS ? c->k : s->before, after = s->after == ALL_ERRORS ? c->k : s->after;
    return (Window){max64(start - before, 0), min64(start + q->m + after, c->g->letters)};
}

static bool known(const Checker *c, uint32_t query, Window w) {
    int32_t i = c->last[query];
    return i >= 0 && w.lo >= c->found.s[i].w.lo && w.hi <= c->found.s[i].w.hi;
}

static void survive(Checker *c, uint32_t query, Window w) {
    int32_t i = c->last[query];
    if (i >= 0 && w.lo <= c->found.s[i].w.hi && w.hi >= c->found.s[i].w.lo) {
        c->found.s[i].w = (Window){min64(w.lo, c->found.s[i].w.lo), max64(w.hi, c->found.s[i].w.hi)};
        return;
    }
    c->last[query] = (int32_t)c->found.count;
    survivors_push(&c->found, query, w);
}

typedef struct {
    int lanes, used;
    int64_t longest;
    uint32_t query[16];
    const Rows *rows[16];
    int64_t at[16], errors[16];
    Window whole[16]; /* what survives if the rows are found */
} Batch;

static void compare_batch(Checker *c, Batch *b) {
    if (!b->used) return;
    for (int i = b->used; i < b->lanes; i++) b->rows[i] = b->rows[0], b->at[i] = b->at[0], b->errors[i] = b->errors[0];
    uint32_t may = rows_compare(b->rows, b->at, b->errors, b->lanes, b->longest, c->g->packed, c->level);
    for (may &= (1u << b->used) - 1; may; may &= may - 1) {
        int i = __builtin_ctz(may);
        survive(c, b->query[i], b->whole[i]);
    }
    b->used = 0;
    b->longest = 0;
}

/* Puts a candidate with its window into a batch. Of a long query only the block
 * of the seed's part is compared. */
static void compare_later(Checker *c, Batch *b, const Candidate *x, const Query *q, const Block *block, Window whole) {
    int i = b->used++;
    b->query[i] = c->seeds->section[x->seed.ref.part].query;
    b->whole[i] = whole;
    Window w = whole;
    b->errors[i] = c->k;
    b->rows[i] = &q->rows;
    if (block) {
        int64_t start = x->pos - x->seed.ref.offset - c->seeds->part[x->seed.ref.part].start + block->from;
        b->rows[i] = &block->rows;
        b->errors[i] = block->errors;
        w = (Window){max64(start - block->errors, whole.lo), min64(start + block->rows.m + block->errors, whole.hi)};
    }
    b->at[i] = w.lo;
    b->longest = max64(b->longest, w.hi - w.lo);
    if (b->used == b->lanes) compare_batch(c, b);
}

/* Drops the waiting places where the letters next to the word's part, or the
 * rest of an exact part, say that nothing can be found. */
static void drop_most(Checker *c) {
    static const Section any = {.match = ~0ull, .m = 1}; /* finds itself everywhere */
    uint64_t match[SECTION_LANES] = {0}, text[SECTION_LANES] = {0};
    uint16_t m[SECTION_LANES] = {0}, errors[SECTION_LANES] = {0};
    const uint8_t *packed = c->g->packed;
    const Section *sections = c->seeds->section;
    const int64_t letters = c->g->letters;
    const bool doubt = c->doubt;
    int kept = 0, waiting = c->waiting;
    for (int from = 0; from < waiting; from += SECTION_LANES) {
        int lanes = 0;
        uint32_t reach = 0; /* the most letters of text that one of them needs */
        for (int i = from; i < waiting && i < from + SECTION_LANES; i++) {
            const Candidate x = c->wait[i];
            const SeedRef s = x.seed.ref;
            if (doubt && (x.seed.word ^ (uint32_t)genome_letters29(packed, x.pos)) << (32 - 2 * s.letters)) c->wrong = true;
            const Section *section = &sections[s.part];
            const PartInfo *part = &c->seeds->part[s.part];
            bool stays = !part->exact || exact_part_there(&c->q[section->query], part, s, packed, x.pos);
            int64_t at = x.pos - s.offset + section->from;
            if (!section->m || at < 0 || at > letters) section = &any, at = 0;
            else reach = section->m + section->errors > reach ? section->m + section->errors : reach;
            match[lanes] = section->match;
            text[lanes] = genome_letters29(packed, at);
            m[lanes] = section->m;
            errors[lanes] = (uint16_t)(section->errors - (section->errors ? s.errors : 0));
            c->wait[from + lanes] = x;
            lanes += stays; /* no branch: it can't be guessed */
        }
        uint32_t may = ~0u;
        if (reach) may = sections_compare(match, text, m, errors, (int)reach + SEED_MAX_ERRORS, c->level);
        for (int i = 0; i < lanes; i++) {
            c->wait[kept] = c->wait[from + i];
            kept += may >> i & 1;
        }
    }
    c->waiting = kept;
}

void checker_flush(Checker *c) {
    drop_most(c);
    Batch small = {.lanes = 16}, large = {.lanes = 8};
    for (int n = 0; n < c->waiting; n++) {
        const Candidate *x = &c->wait[n];
        uint32_t query = c->seeds->section[x->seed.ref.part].query;
        const Query *q = &c->q[query];
        Window w = place(c, x, q);
        if (w.hi - w.lo < q->m - c->k || known(c, query, w)) continue;
        const Block *block = q->words > 1 ? &c->seeds->block[x->seed.ref.part] : NULL;
        c->spent[query] += block ? block->rows.m + 2 * block->errors : q->m + 2 * c->k;
        if (c->spent[query] > (c->to - c->from) * 4) { /* comparing many at once is about 4 times as fast */
            survive(c, query, (Window){max64(c->from - q->m - c->k, 0), min64(c->to + q->m + c->k, c->g->letters)});
            continue;
        }
        compare_later(c, (block ? block->rows.m : q->m) <= 32 ? &small : &large, x, q, block, w);
    }
    compare_batch(c, &small);
    compare_batch(c, &large);
    c->waiting = 0;
}

static int by_place(const void *a, const void *b) {
    const Survivor *x = a, *y = b;
    if (x->query != y->query) return x->query < y->query ? -1 : 1;
    return (x->w.lo > y->w.lo) - (x->w.lo < y->w.lo);
}

void survivors_collect(Survivors *s, int threads, Windows *windows) {
    int64_t n = 0;
    for (int i = 0; i < threads; i++) n += s[i].count;
    Survivor *all = xmalloc((size_t)n * sizeof *all);
    n = 0;
    for (int i = 0; i < threads; i++) {
        if (s[i].count) memcpy(all + n, s[i].s, (size_t)s[i].count * sizeof *all);
        n += s[i].count;
        xfree(s[i].s);
        s[i] = (Survivors){0};
    }
    qsort(all, (size_t)n, sizeof *all, by_place);
    for (int64_t i = 0; i < n; i++) windows_add(&windows[all[i].query], all[i].w.lo, all[i].w.hi);
    xfree(all);
}

void checkers_finish(Checker *c, int threads, Windows *windows) {
    Survivors *s = xmalloc((size_t)threads * sizeof *s);
    for (int i = 0; i < threads; i++) {
        s[i] = c[i].found;
        xfree(c[i].last);
        xfree(c[i].spent);
    }
    survivors_collect(s, threads, windows);
    xfree(s);
}
