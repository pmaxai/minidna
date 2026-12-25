/* See check.h. */
#include "check.h"
#include "anchors.h"
#include "rows.h"
#include "util.h"
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

void checker_init(Checker *c, const Genome *g, const Query *q, int64_t n, int64_t k, const Seeds *seeds) {
    *c = (Checker){.g = g, .q = q, .n = n, .k = k, .level = cpu_level(), .seeds = seeds};
    c->recent = xmalloc(RECENT * sizeof *c->recent);
    memset(c->recent, -1, RECENT * sizeof *c->recent);
    c->spent = xmalloc((size_t)n * sizeof *c->spent);
}

void checker_begin(Checker *c, int64_t from, int64_t to) {
    c->from = from;
    c->to = to;
    memset(c->spent, 0, (size_t)c->n * sizeof *c->spent);
}

/* Whether the letters of an exact part stand around its word: as many as one load gives. */
static bool exact_part_there(const Query *q, const PartInfo *p, SeedRef s, const uint8_t *packed, int64_t pos) {
    int64_t offset = (int64_t)s.offset - p->ahead; /* in the part */
    int64_t first = max64(offset + s.letters - SEED_MOST_EXACT, 0), len = min64(SEED_MOST_EXACT, p->exact - first), at = pos - offset + first;
    if (at < 0) return false;
    return !((genome_letters29(packed, at) ^ genome_letters29(q->packed, p->start + p->ahead + first)) << (64 - 2 * len));
}

/* --- survivors ------------------------------------------------------------ */
static void survivors_push(Survivors *s, uint32_t query, Window w) {
    s->queries = max64(s->queries, (int64_t)query + 1);
    s->s = grow(s->s, &s->cap, s->count + 1, sizeof *s->s);
    s->s[s->count++] = (Survivor){query, w};
}

void survivors_add(Survivors *s, uint32_t query, int64_t lo, int64_t hi) {
    Survivor *last = s->count ? &s->s[s->count - 1] : NULL;
    if (last && last->query == query && lo <= last->w.hi && hi >= last->w.lo)
        last->w = (Window){min64(lo, last->w.lo), max64(hi, last->w.hi)};
    else survivors_push(s, query, (Window){lo, hi});
}

static Window place(const Checker *c, SeedRef ref, int64_t pos, const Query *q) {
    const PartInfo *s = &c->seeds->part[ref.part];
    int64_t start = pos - ref.offset - s->start, before = s->before == ALL_ERRORS ? c->k : s->before, after = s->after == ALL_ERRORS ? c->k : s->after;
    return (Window){max64(start - before, 0), min64(start + q->m + after, c->g->letters)};
}

/* Where the number of the survivor stands that this window may touch, or -1. Many words lead to the same hit, and with an index they
 * come in no order: so what is known for each stretch of the genome has to be remembered, not only the last one. */
static int32_t *recent(const Checker *c, uint32_t query, Window w) {
    enum { STRETCH = 1024 };
    uint64_t key = (uint64_t)(w.lo / STRETCH) << 15 | query;
    return &c->recent[key * 0x9e3779b97f4a7c15u >> 32 & (RECENT - 1)];
}

static bool known(const Checker *c, uint32_t query, Window w) {
    int32_t i = *recent(c, query, w);
    return i >= 0 && c->found.s[i].query == query && w.lo >= c->found.s[i].w.lo && w.hi <= c->found.s[i].w.hi;
}

static void survive(Checker *c, uint32_t query, Window w) {
    int32_t *newest = recent(c, query, w), i = *newest;
    if (i >= 0 && c->found.s[i].query == query && w.lo <= c->found.s[i].w.hi && w.hi >= c->found.s[i].w.lo) {
        c->found.s[i].w = (Window){min64(w.lo, c->found.s[i].w.lo), max64(w.hi, c->found.s[i].w.hi)};
        return;
    }
    *newest = (int32_t)c->found.count;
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
static void compare_later(Checker *c, Batch *b, SeedRef ref, int64_t pos, const Query *q, const Block *block, Window whole) {
    int i = b->used++;
    b->query[i] = c->seeds->section[ref.part].query;
    b->whole[i] = whole;
    Window w = whole;
    b->errors[i] = c->k;
    b->rows[i] = &q->rows;
    if (block) {
        int64_t start = pos - ref.offset - c->seeds->part[ref.part].start + block->from;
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
            const SeedRef s = c->ref[i];
            const int64_t pos = c->pos[i];
            if (doubt && (c->word[i] ^ (uint32_t)genome_letters29(packed, pos)) << (32 - 2 * s.letters)) c->wrong = true;
            const Section *section = &sections[s.part];
            int64_t at = pos - s.offset + section->from;
            if (!section->m || at < 0 || at > letters) section = &any, at = 0;
            else reach = section->m + section->errors > reach ? section->m + section->errors : reach;
            match[lanes] = section->match;
            text[lanes] = genome_letters29(packed, at);
            m[lanes] = section->m;
            errors[lanes] = (uint16_t)(section->errors - (section->errors ? s.errors : 0));
            lanes++;
        }
        uint32_t may = ~0u;
        if (reach) may = sections_compare(match, text, m, errors, (int)reach + SEED_MAX_ERRORS, c->level);
        for (int i = 0; i < lanes; i++) { /* no branch: it can't be guessed */
            c->ref[kept] = c->ref[from + i], c->pos[kept] = c->pos[from + i];
            kept += may >> i & 1;
        }
    }
    /* The exact parts afterwards: each needs loads of its own, and few places are left. */
    waiting = kept, kept = 0;
    for (int i = 0; i < waiting; i++) {
        const SeedRef s = c->ref[i];
        const int64_t pos = c->pos[i];
        const Section *section = &sections[s.part];
        c->ref[kept] = s, c->pos[kept] = pos;
        kept += !section->exact || exact_part_there(&c->q[section->query], &c->seeds->part[s.part], s, packed, pos);
    }
    c->waiting = kept;
}

#if defined(__x86_64__)
#include <immintrin.h>
/* Whether at one of the waiting places the word is not there. */
__attribute__((target("avx512f,avx512bw,avx512dq,avx512vl"))) static bool word_missing_avx512(const Checker *c) {
    __mmask8 wrong = 0;
    for (int i = 0; i < c->waiting; i += 8) {
        __mmask8 some = (__mmask8)(c->waiting - i < 8 ? (1 << (c->waiting - i)) - 1 : 255);
        __m512i pos = _mm512_maskz_loadu_epi64(some, c->pos + i), two = _mm512_slli_epi64(_mm512_and_si512(pos, _mm512_set1_epi64(3)), 1);
        __m512i there = _mm512_srlv_epi64(_mm512_mask_i64gather_epi64(_mm512_setzero_si512(), some, _mm512_srli_epi64(pos, 2), c->g->packed, 1), two);
        __m256i ref = _mm256_maskz_loadu_epi32(some, c->ref + i), letters = _mm256_and_si256(_mm256_srli_epi32(ref, 25), _mm256_set1_epi32(31));
        __m256i unused = _mm256_sub_epi32(_mm256_set1_epi32(32), _mm256_add_epi32(letters, letters)); /* bits; if all 32, the shift gives 0 */
        __m256i other = _mm256_xor_si256(_mm512_cvtepi64_epi32(there), _mm256_maskz_loadu_epi32(some, c->word + i));
        other = _mm256_sllv_epi32(other, unused);
        wrong |= _mm256_mask_test_epi32_mask(some, other, other);
    }
    return wrong;
}

/* The same as drop_most with everything that belongs to 8 places loaded at once. */
__attribute__((target("avx512f,avx512bw,avx512dq,avx512vl"))) static void drop_most_avx512(Checker *c) {
    _Static_assert(sizeof(Section) == 16 && offsetof(Section, from) == 8 && offsetof(Section, m) == 14 && offsetof(Section, errors) == 15, "taken apart here");
    const Section *sections = c->seeds->section;
    const uint8_t *packed = c->g->packed;
    const __m512i zero = _mm512_setzero_si512(), low8 = _mm512_set1_epi64(255), three = _mm512_set1_epi64(3), letters = _mm512_set1_epi64(c->g->letters);
    int kept = 0, waiting = c->waiting;
    for (int from = 0; from < waiting; from += SECTION_LANES) {
        uint64_t match[SECTION_LANES], text[SECTION_LANES];
        uint16_t m[SECTION_LANES] = {0}, errors[SECTION_LANES] = {0};
        __m512i reach = zero;
        uint32_t stays = waiting - from < SECTION_LANES ? (1u << (waiting - from)) - 1 : ~0u, exact = 0;
        /* what is behind the last place is looked at, too: it has to be a place that exists */
        for (int i = waiting; i < from + SECTION_LANES && i < (waiting + 7) / 8 * 8; i++) c->ref[i] = c->ref[from], c->pos[i] = c->pos[from];
        for (int i = 0; i < SECTION_LANES; i += 8) {
            if (from + i >= waiting) {
                _mm512_storeu_si512(match + i, zero), _mm512_storeu_si512(text + i, zero);
                continue;
            }
            __m512i ref = _mm512_cvtepu32_epi64(_mm256_loadu_si256((const __m256i *)(const void *)(c->ref + from + i)));
            __m512i two = _mm512_slli_epi64(_mm512_and_si512(ref, _mm512_set1_epi64(SEEDS_MOST_PARTS - 1)), 1); /* numbers of 8 bytes per section */
            __m512i first = _mm512_i64gather_epi64(two, sections, 8), rest = _mm512_i64gather_epi64(two, (const char *)sections + 8, 8);
            __m512i many = _mm512_and_si512(_mm512_srli_epi64(rest, 48), low8), most = _mm512_srli_epi64(rest, 56);
            __m512i offset = _mm512_and_si512(_mm512_srli_epi64(ref, 19), _mm512_set1_epi64(63));
            __m512i begin = _mm512_srai_epi64(_mm512_slli_epi64(rest, 32), 32);
            __m512i at = _mm512_add_epi64(_mm512_sub_epi64(_mm512_loadu_si512(c->pos + from + i), offset), begin);
            exact |= (uint32_t)_mm512_movepi64_mask(_mm512_slli_epi64(rest, 16)) << i;
            /* a section that finds itself everywhere, where there is none or it would be outside of the genome */
            __mmask8 any = _mm512_testn_epi64_mask(many, many) | _mm512_cmplt_epi64_mask(at, zero) | _mm512_cmpgt_epi64_mask(at, letters);
            first = _mm512_mask_set1_epi64(first, any, -1), many = _mm512_mask_set1_epi64(many, any, 1);
            most = _mm512_mask_mov_epi64(most, any, zero), at = _mm512_mask_mov_epi64(at, any, zero);
            reach = _mm512_max_epu64(reach, _mm512_maskz_add_epi64((__mmask8)~any, many, most));
            most = _mm512_mask_sub_epi64(most, _mm512_test_epi64_mask(most, most), most, _mm512_srli_epi64(ref, 30));
            __m512i there = _mm512_i64gather_epi64(_mm512_srli_epi64(at, 2), packed, 1);
            _mm512_storeu_si512(match + i, first);
            _mm512_storeu_si512(text + i, _mm512_srlv_epi64(there, _mm512_slli_epi64(_mm512_and_si512(at, three), 1)));
            _mm_storeu_si128((__m128i *)(void *)(m + i), _mm512_cvtepi64_epi16(many));
            _mm_storeu_si128((__m128i *)(void *)(errors + i), _mm512_cvtepi64_epi16(most));
        }
        int far = (int)_mm512_reduce_max_epu64(reach);
        if (far && stays) stays &= sections_compare(match, text, m, errors, far + SEED_MAX_ERRORS, c->level);
        /* the exact parts afterwards, as in drop_most */
        for (exact &= stays; exact; exact &= exact - 1) {
            int i = from + __builtin_ctz(exact);
            const SeedRef s = c->ref[i];
            if (!exact_part_there(&c->q[sections[s.part].query], &c->seeds->part[s.part], s, packed, c->pos[i])) stays &= ~(1u << (i - from));
        }
        for (int i = 0; i < SECTION_LANES && from + i < waiting; i += 8) {
            __mmask8 stay = (__mmask8)(stays >> i);
            __m256i ref = _mm256_loadu_si256((const __m256i *)(const void *)(c->ref + from + i));
            __m512i pos = _mm512_loadu_si512(c->pos + from + i);
            _mm256_storeu_si256((__m256i *)(void *)(c->ref + kept), _mm256_maskz_compress_epi32(stay, ref));
            _mm512_storeu_si512(c->pos + kept, _mm512_maskz_compress_epi64(stay, pos));
            kept += __builtin_popcount(stay);
        }
    }
    c->waiting = kept;
}
#endif

/* Whether the exact letters of a query stand anywhere where a hit in this window, which `place` gave, could have them. */
static bool exact_near(const Checker *c, const Query *q, Window w) {
    enum { MOST = 12 }; /* with more errors nearly always */
    if (c->k > MOST) return true;
    int64_t from = q->anchor.right ? w.hi - q->exact_end - 2 * c->k : w.lo + q->exact_start;
    return anchor_near(&q->anchor, c->g->packed, c->g->letters, from, from + 2 * c->k + 1);
}

void checker_flush(Checker *c) {
#if defined(__x86_64__)
    if (c->level >= 3) {
        if (c->doubt && word_missing_avx512(c)) c->wrong = true;
        drop_most_avx512(c);
    } else
#endif
        drop_most(c);
    Batch small = {.lanes = 16}, large = {.lanes = 8};
    for (int n = 0; n < c->waiting; n++) {
        const SeedRef ref = c->ref[n];
        const int64_t pos = c->pos[n];
        uint32_t query = c->seeds->section[ref.part].query;
        const Query *q = &c->q[query];
        Window w = place(c, ref, pos, q);
        if (w.hi - w.lo < q->m - c->k || known(c, query, w)) continue;
        if (query_has_exact(q) && !exact_near(c, q, w)) continue;
        const Block *block = q->words > 1 ? &c->seeds->block[ref.part] : NULL;
        c->spent[query] += block ? block->rows.m + 2 * block->errors : q->m + 2 * c->k;
        if (c->spent[query] > (c->to - c->from) * 4) { /* comparing many at once is about 4 times as fast */
            survive(c, query, (Window){max64(c->from - q->m - c->k, 0), min64(c->to + q->m + c->k, c->g->letters)});
            continue;
        }
        compare_later(c, (block ? block->rows.m : q->m) <= 32 ? &small : &large, ref, pos, q, block, w);
    }
    compare_batch(c, &small);
    compare_batch(c, &large);
    c->waiting = 0;
}

static int by_begin(const void *a, const void *b) {
    const Window *x = a, *y = b;
    return (x->lo > y->lo) - (x->lo < y->lo);
}

/* Merges a[0..m) and a[m..n), both sorted, into b. */
static void merge(const Window *a, int64_t m, int64_t n, Window *b) {
    int64_t i = 0, j = m;
    for (int64_t x = 0; x < n; x++) {
        const bool second = i == m || (j < n && a[j].lo < a[i].lo);
        b[x] = a[second ? j++ : i++];
    }
}

/* Sorts n windows with *room for as many, which is allocated when it is needed. They come from each thread nearly in the order of the genome, so
 * mostly there are only a few sorted runs to merge. Returns where the result is. */
static Window *sort_windows(Window *a, int64_t n, Window **room, int64_t *cap) {
    enum { MOST = 512 };
    int64_t begin[MOST + 1], runs = 1;
    begin[0] = 0;
    for (int64_t i = 1; i < n; i++) {
        if (a[i].lo >= a[i - 1].lo) continue;
        if (runs == MOST) {
            qsort(a, (size_t)n, sizeof *a, by_begin);
            return a;
        }
        begin[runs++] = i;
    }
    if (runs == 1) return a;
    Window *b = *room = grow(*room, cap, n, sizeof *b);
    for (begin[runs] = n; runs > 1; runs = (runs + 1) / 2) {
        for (int64_t i = 0; i < runs; i += 2) {
            const int64_t from = begin[i], middle = begin[i + 1], to = i + 2 <= runs ? begin[i + 2] : middle;
            merge(a + from, middle - from, to - from, b + from);
            begin[i / 2] = from;
        }
        begin[(runs + 1) / 2] = n;
        Window *merged = b;
        b = a, a = merged;
    }
    return a;
}

/* Moving the survivors: first each list by itself, then each query by itself. */
typedef struct {
    Survivors *s; /* the lists */
    int64_t queries;
    int64_t *at; /* for every list, one number for each query: how many it has, then where the next one goes */
    int64_t *end; /* of each query in `all` */
    Window *all, **room; /* room: for each worker */
    int64_t *room_cap;
    Windows *windows;
} Collecting;

static void count_list(void *ctx, int64_t list, int worker) {
    const Collecting *c = ctx;
    const Survivors *s = &c->s[list];
    int64_t *at = c->at + list * c->queries;
    (void)worker;
    for (int64_t i = 0; i < s->count; i++) at[s->s[i].query]++;
}

static void place_list(void *ctx, int64_t list, int worker) {
    const Collecting *c = ctx;
    Survivors *s = &c->s[list];
    int64_t *at = c->at + list * c->queries;
    (void)worker;
    for (int64_t i = 0; i < s->count; i++) c->all[at[s->s[i].query]++] = s->s[i].w;
    xfree(s->s);
    *s = (Survivors){0};
}

static void sort_query(void *ctx, int64_t query, int worker) {
    const Collecting *c = ctx;
    const int64_t from = query ? c->end[query - 1] : 0, count = c->end[query] - from;
    if (!count) return;
    const Window *w = sort_windows(c->all + from, count, &c->room[worker], &c->room_cap[worker]);
    Windows *out = &c->windows[query];
    out->w = grow(out->w, &out->cap, out->count + count, sizeof *w);
    for (int64_t j = 0; j < count; j++) windows_add(out, w[j].lo, w[j].hi);
}

void survivors_collect(Survivors *s, int threads, Windows *windows) {
    enum { WORTH = 40000 }; /* starting threads three times takes as long as so many */
    int64_t queries = 0, n = 0;
    for (int t = 0; t < threads; t++) queries = max64(queries, s[t].queries), n += s[t].count;
    const int workers = n < WORTH ? 1 : threads;
    Collecting c = {.s = s, .queries = queries, .windows = windows};
    if (!n) return;
    c.at = xcalloc((size_t)(queries * threads + queries + workers), sizeof *c.at), c.end = c.at + queries * threads, c.room_cap = c.end + queries;
    c.room = xcalloc((size_t)workers, sizeof *c.room);
    run_tasks(workers, threads, count_list, &c);
    int64_t before = 0;
    for (int64_t i = 0; i < queries; i++) {
        for (int t = 0; t < threads; t++) {
            const int64_t count = c.at[t * queries + i];
            c.at[t * queries + i] = before, before += count;
        }
        c.end[i] = before;
    }
    c.all = xmalloc_large((size_t)n * sizeof *c.all);
    run_tasks(workers, threads, place_list, &c);
    run_tasks(workers, queries, sort_query, &c);
    for (int i = 0; i < workers; i++) xfree(c.room[i]);
    xfree(c.all), xfree(c.room), xfree(c.at);
}

void checkers_finish(Checker *c, int threads, Windows *windows) {
    Survivors *s = xmalloc((size_t)threads * sizeof *s);
    for (int i = 0; i < threads; i++) {
        s[i] = c[i].found;
        xfree(c[i].recent);
        xfree(c[i].spent);
    }
    survivors_collect(s, threads, windows);
    xfree(s);
}
