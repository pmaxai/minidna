/* See text.h. */
#include "text.h"
#include "check.h"
#include "rows.h"
#include "genome.h"
#include "starts.h"
#include "util.h"
#include "wave.h"
#include <string.h>

enum { UNIT = 32, UNITS = TEXT_MOST / UNIT }; /* a bit of a mask stands for so many letters of the text */

/* Letters [start, start + size) of the query; size is 32 or 64. */
static Rows section(const Query *q, int64_t start, int size) {
    Rows r = {.m = size};
    int64_t w = start / 64;
    int shift = (int)(start % 64);
    for (int c = 0; c < 4; c++) {
        const uint64_t *eq = q->eq + c * q->words;
        uint64_t x = eq[w] >> shift | (shift && w + 1 < q->words ? eq[w + 1] << (64 - shift) : 0);
        r.high[c] = size == 64 ? x : x << (64 - size) | ((1ull << (64 - size)) - 1);
    }
    return r;
}

/* How many sections of `size` letters it takes until one has so few errors that this is rare by chance; 0: too many. */
static int64_t sections_needed(const TextSearch *t, int size) {
    int64_t most = size == 64 ? 24 : 8, needed = t->k / (most + 1) + 1;
    return needed * size <= t->q[0].m && needed * t->strands <= TEXT_MOST_LOOKS ? needed : 0;
}

void text_prepare(TextSearch *t) {
    enum { MOST_WORDS = 16 }; /* so that nothing below allocates memory */
    int64_t m = t->q[0].m;
    t->fits = t->q[0].words <= MOST_WORDS && (t->k <= STARTS_FEW || !query_has_exact(&t->q[0]));
    t->looks = 0;
    if (!t->fits) return;
    if (m <= 64) {
        for (int s = 0; s < t->strands; s++) t->look[t->looks++] = (Look){t->q[s].rows, s, t->k, 0};
        return;
    }
    /* If k errors are shared out over n sections, one has at most k / n. */
    int64_t few = sections_needed(t, 64), many = sections_needed(t, 32), n = many && (!few || many <= 2 * few) ? many : few;
    int size = n == many ? 32 : 64;
    if (few == many) size = 32;
    for (int64_t i = 0; i < n; i++)
        for (int s = 0; s < t->strands; s++) {
            int64_t start = n > 1 ? i * (m - size) / (n - 1) : 0;
            t->look[t->looks++] = (Look){section(&t->q[s], start, size), s, t->k / n, m - start - size};
        }
}

/* The units with letters [from, to) of n. */
static uint64_t units(int64_t from, int64_t to, int64_t n) {
    from = max64(from, 0) / UNIT, to = (min64(to, n) + UNIT - 1) / UNIT;
    return from < to ? (~0ull >> (UNITS - (to - from))) << from : 0;
}

/* For each strand, the units where hits may have their last letter. Every lane looks at a part
 * of the packed text and the letters before it. Other letters count as A. */
static void look(const TextSearch *t, const uint8_t *packed, int64_t n, uint64_t may[2]) {
    int64_t m = t->look[0].rows.m, before = m + t->look[0].errors;
    int lanes = m <= 32 ? 16 : 8, together = t->strands; /* sections in one comparison */
    int64_t best = INT64_MAX;
    for (int c = t->strands; c <= lanes && best > 0; c *= 2) {
        int64_t time = (t->looks + c - 1) / c * (max64(n * c / lanes, 8) + before);
        if (time < best) best = time, together = c;
        if (c >= t->looks) break;
    }
    int each = lanes / together;
    int64_t part = max64((n + each - 1) / each, 8); /* the lanes behind the text only see what stands for A there */
    const Rows *rows[16];
    int64_t at[16], errors[16];
    may[0] = may[1] = 0;
    for (int first = 0; first < t->looks; first += together) {
        for (int i = 0; i < lanes; i++) {
            rows[i] = &t->look[min64(first + i / each, t->looks - 1)].rows;
            errors[i] = t->look[0].errors;
            at[i] = min64(max64(i % each * part - before, 0), n);
        }
        for (uint32_t found = rows_compare(rows, at, errors, lanes, part + before, packed, t->level); found; found &= found - 1) {
            int i = __builtin_ctz(found);
            const Look *l = &t->look[min64(first + i / each, t->looks - 1)];
            /* the section ends within the part, and the rest of the query stands behind it */
            int64_t from = i % each * part + l->behind;
            may[l->strand] |= units(from - t->k - 1, from + part + t->k + 1, n);
        }
    }
}

/* The hits of one strand, one after the other. */
typedef struct {
    uint64_t may;            /* units where hits may end; the costs of others are not known, but above k */
    int32_t cost[TEXT_MOST];
    int64_t at; /* where to go on */
    Hit next;
    bool more;
} Strand;

static inline bool is_hit(const Strand *s, int64_t j, int64_t k) { return s->may >> (j / UNIT) & 1 && s->cost[j] <= k; }

/* The first place from j on that is a hit, or n. */
static int64_t next_hit(const Strand *s, int64_t j, int64_t n, int64_t k) {
    while (j < n) {
        uint64_t left = s->may >> (j / UNIT);
        if (!left) return n;
        if (!(left & 1)) j = (j / UNIT + __builtin_ctzll(left)) * UNIT;
        for (int64_t end = min64((j / UNIT + 1) * UNIT, n); j < end; j++)
            if (s->cost[j] <= k) return j;
    }
    return n;
}

/* The costs in all units of s->may, and the codes of all letters that a match there can have. */
static void find_costs(Strand *s, const TextSearch *t, const Query *q, const char *text, int64_t n, uint8_t *code) {
    int64_t reach = q->m + t->k; /* the longest match */
    for (uint64_t may = s->may; may;) {
        int64_t first = __builtin_ctzll(may) * UNIT, end = first;
        /* in one go with all units that begin before starting again would pay off */
        while (may && __builtin_ctzll(may) * UNIT <= end + reach) end = (__builtin_ctzll(may) + 1) * UNIT, may &= may - 1;
        int64_t from = max64(first - reach, 0);
        end = min64(end, n);
        letters_codes(text + from, end - from, code + from);
        /* the costs before `first` may be too high; nobody looks at them */
        if (wave_fits(q, t->level)) wave_costs(q, code + from, end - from, t->k, s->cost + from, t->level);
        else query_costs(q, code + from, end - from, t->k, s->cost + from);
    }
    int32_t unused;
    for (int64_t j = 0; query_has_exact(q) && (j = next_hit(s, j, n, t->k)) < n; j++) s->cost[j] = starts_one(q, code, j + 1, t->k, &unused);
}

static void advance(Strand *s, const TextSearch *t, const Query *q, const uint8_t *code, int64_t n) {
    int64_t j = next_hit(s, s->at, n, t->k);
    s->more = j < n;
    if (!s->more) return;
    int64_t best = j++;
    for (; !t->all && j < n && is_hit(s, j, t->k); j++)
        if (s->cost[j] < s->cost[best]) best = j;
    s->at = j;
    int32_t len = 0;
    if (query_has_exact(q)) starts_one(q, code, best + 1, s->cost[best], &len);
    else len = (int32_t)query_length(q, code, best + 1, s->cost[best]);
    s->next = (Hit){0, best + 1 - len, best + 1, s->cost[best], q->strand};
}

static TextResult find(const TextSearch *t, const char *text, int64_t n, const uint64_t may[2], TextHitFn fn, void *ctx) {
    uint8_t code[TEXT_MOST];
    Strand s[2];
    for (int i = 0; i < 2; i++) {
        s[i].may = may[i], s[i].at = 0, s[i].more = false;
        if (!may[i]) continue;
        find_costs(&s[i], t, &t->q[i], text, n, code);
        advance(&s[i], t, &t->q[i], code, n);
    }
    while (s[0].more || s[1].more) {
        int i = !s[0].more || (s[1].more && s[1].next.end < s[0].next.end);
        if (!fn(ctx, &s[i].next)) return TEXT_STOPPED;
        advance(&s[i], t, &t->q[i], code, n);
    }
    return TEXT_DONE;
}

TextResult text_search(const TextSearch *t, const char *text, int64_t n, TextHitFn fn, void *ctx) {
    enum { REACH = 64 * 3 + 64 }; /* letters that the comparison may read behind the text */
    if (!t->fits || n > TEXT_MOST) return TEXT_UNFIT;
    uint8_t packed[(TEXT_MOST + 2 * REACH) / 4 + 16];
    if (!letters_pack(text, n, packed, t->level)) return TEXT_UNFIT;
    if (n < t->q[0].m - t->k) return TEXT_DONE;
    memset(packed + (n + 3) / 4, 0, (REACH + REACH) / 4 + 8);
    uint64_t may[2] = {units(0, n, n), t->strands > 1 ? units(0, n, n) : 0};
    if (t->looks) look(t, packed, n, may);
    return may[0] | may[1] ? find(t, text, n, may, fn, ctx) : TEXT_DONE;
}
