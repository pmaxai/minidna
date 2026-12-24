/* See starts.h. The distance table of Sellers (J. Algorithms 1980), only the
 * diagonals that a hit with so few errors can touch. Every cell holds cost and
 * start together in one number, cost * one + (width - 1 - diagonal of the
 * start), so the smaller number is the smaller cost and then the later start,
 * and taking the minimum keeps the right start on its own. */
#include "starts.h"
#include "util.h"
#include <math.h>
#include <string.h>

enum {
    MOST_WIDTH = 256, MOST_WIDTH_WIDE = 2048, /* diagonals with numbers of 16 and of 32 bits */
    WILD = 31, /* fits every letter, and also NOTHING */
    NOTHING = 16, /* like N */
};

typedef struct {
    int64_t m, width; /* a power of 2 times the lanes */
    int64_t first, n; /* the diagonals of the ends */
    int32_t one, limit; /* limit: more errors than any hit has */
    const int32_t *first_row; /* what every diagonal begins with, or NULL: cost 0 and its own start */
    /* all of these are numbers of 16 or of 32 bits */
    const void *pattern; /* backwards, WILD behind it, both sides padded */
    const void *text;    /* bits of the letters; [0] is right of column 0 of diagonal 0 */
    void *out;           /* per end: the vector that holds it */
} Band;

typedef void (*BandFn)(const Band *b);

#if defined(__x86_64__)
#include <immintrin.h>

#define CELL int16_t
#define CELL_BYTES 2
#define CELLS(x) x##16
#define CELLS_MASK(x) x##16_mask
#define SIZED(x) x
#define WIDEST MOST_WIDTH
#include "starts_layouts.h"
#define CELL int32_t
#define CELL_BYTES 4
#define CELLS(x) x##32
#define CELLS_MASK(x) x##32_mask
#define SIZED(x) x##_wide
#define WIDEST MOST_WIDTH_WIDE
#include "starts_layouts.h"

/* The bits of n letters, and up to 15 more. */
__attribute__((target("ssse3"))) static void letter_bits(const uint8_t *code, int64_t n, int16_t *bits) {
    const __m128i bit = _mm_setr_epi8(1, 2, 4, 8, NOTHING, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    for (int64_t i = 0; i < n; i += 16) {
        __m128i b = _mm_shuffle_epi8(bit, _mm_loadu_si128((const __m128i *)(const void *)(code + i)));
        _mm_storeu_si128((__m128i *)(void *)(bits + i), _mm_unpacklo_epi8(b, _mm_setzero_si128()));
        _mm_storeu_si128((__m128i *)(void *)(bits + i + 8), _mm_unpackhi_epi8(b, _mm_setzero_si128()));
    }
}

/* The narrowest vectors that hold the whole band, else the widest there are. */
static BandFn choose_band(int level, bool wide, int64_t need, int64_t *width, int *lanes) {
    int64_t cell = wide ? 4 : 2, unit = 64 / cell; /* diagonals in the smallest vectors, of 32 bytes for wide numbers */
    BandFn run = wide ? run_avx2_wide : run_sse;
    if (!wide) unit = 16;
    if (!wide && level >= 2 && need > 16) unit = 32, run = run_avx2;
    if (level >= 3 && need > 2 * 32 / cell) unit = 128 / cell, run = wide ? run_avx512_wide : run_avx512;
    *lanes = (int)unit / 2;
    *width = (need + unit - 1) / unit * unit;
    return run;
}
#else
static void letter_bits(const uint8_t *code, int64_t n, int16_t *bits) { (void)code, (void)n, (void)bits; }
static BandFn choose_band(int level, bool wide, int64_t need, int64_t *width, int *lanes) {
    return (void)level, (void)wide, *width = need, *lanes = 1, NULL;
}
#endif

/* Turns n numbers of 16 bits into numbers of 32 bits, in the same place. */
static void widen(int16_t *p, int64_t n) {
    for (int64_t i = n - 1; i >= 0; i--) {
        int32_t x = p[i];
        memcpy(p + 2 * i, &x, sizeof x);
    }
}

enum { PAD = MOST_WIDTH_WIDE / 2 + 32 };

/* The letters of a query that may have errors, and where they end if the query ends right behind text[j]. */
static const uint8_t *free_letters(const Query *q) { return q->set + q->exact_start; }
static int64_t free_count(const Query *q) { return q->m - q->exact_start - q->exact_end; }

/* Whether the n letters of `set` match those before text[end]. */
static bool matches(const uint8_t *set, int64_t n, const uint8_t *text, int64_t end) {
    if (end < n) return false;
    for (int64_t i = 0; i < n; i++)
        if (!(set[i] >> text[end - n + i] & 1)) return false;
    return true;
}

static void prepare(Starts *s, const Query *q, bool wide) {
    if (s->q == q && s->wide == wide) return;
    s->q = q, s->wide = wide;
    const uint8_t *set = free_letters(q);
    int64_t m = free_count(q), n = m + 2 * PAD;
    s->pattern = grow(s->pattern, &s->pattern_cap, n, sizeof(int32_t));
    int16_t *p = s->pattern;
    memset(p, 0, PAD * sizeof *p);
    for (int64_t i = 0; i < m; i++) p[PAD + i] = set[m - 1 - i];
    for (int64_t i = 0; i < PAD; i++) p[PAD + m + i] = WILD;
    if (wide) widen(p, n);
}

/* The band's first row for a query with exact letters at its start: the free ones may only begin behind
 * those, or further on with one error for each letter between. text[from] is right of column 0 of
 * diagonal 0. False if the exact letters stand nowhere there. */
static bool make_first_row(Starts *s, const Query *q, const uint8_t *text, int64_t from, int64_t there, Band *b) {
    s->first_row = grow(s->first_row, &s->first_row_cap, b->width, sizeof *s->first_row);
    int32_t before = b->limit;
    bool any = false;
    for (int64_t d = 0; d < b->width; d++) {
        bool here = from + d <= there && matches(q->set, q->exact_start, text, from + d);
        before = here ? (int32_t)(b->width - 1 - d) : before + b->one < b->limit ? before + b->one : b->limit;
        s->first_row[d] = before;
        any |= here;
    }
    b->first_row = s->first_row;
    return any;
}

/* Whether a band is worth it for n ends, else they go one by one (query_length). In nanoseconds per row of the
 * query: one by one takes longer for more errors, as more blocks can hold them; a band has all of its diagonals. */
static bool band_pays_off(const Query *q, int64_t n, int64_t k, int64_t width, int lanes, bool wide) {
    const int bytes = lanes * (wide ? 4 : 2);
    const double vectors = (double)width / 2 / lanes;
    const double band = bytes == 64 ? 5 + 5 * vectors : bytes == 32 ? 6 + 2.7 * vectors : 3 + 3 * vectors;
    return n * q->words >= 3 && band < (double)n * fmin(3.5 * (double)q->words, 10 + 0.065 * (double)k);
}

/* Up to n ends together; how many, or 0 if this is not the way for them. Either their costs are known and
 * the lengths wanted (len[i * stride]), or `known` is NULL and the costs are wanted, too: cost[i] becomes more
 * than k where there is none up to that, and its length means nothing. */
static int64_t find_some(Starts *s, const Query *q, const uint8_t *text, int64_t first, int64_t n, const int32_t *known, int32_t *len,
                         int64_t stride, int64_t k, int32_t *cost) {
    const bool exact = query_has_exact(q);
    const int64_t m = free_count(q);
    first -= q->exact_end;
    n = min64(n, MOST_WIDTH_WIDE);
    for (int64_t i = 0; known && i < n; i++) k = max64(k, known[i]);
    if (k >= MOST_WIDTH_WIDE / 2) return 0;
    n = min64(n, max64(64 - 2 * k, 4 * k)); /* a long run in pieces that use the band well */
    Band b = {.m = m, .first = k};
    BandFn run;
    int lanes, bits;
    bool wide = false;
    for (;; wide = true) {
        b.n = min64(n, (wide ? MOST_WIDTH_WIDE : MOST_WIDTH) - 2 * k);
        if (b.n * q->words >= 3 || (exact && b.n > 0)) {
            run = choose_band(s->level, wide, b.n + 2 * k, &b.width, &lanes);
            bits = 64 - __builtin_clzll((uint64_t)b.width - 1);
            if ((k + 3) << bits <= (wide ? INT32_MAX : INT16_MAX)) {
                if (!exact && !band_pays_off(q, b.n, k, b.width, lanes, wide)) return 0;
                break;
            }
        } else if (b.n == n) return 0;
        if (wide || s->level < 2) return 0;
    }
    n = b.n;
    b.one = 1 << bits;
    b.limit = (int32_t)((k + 1) << bits | (b.one - 1));
    /* diagonal 0 starts at this letter, which may lie before the text; the band never reads more than `letters` */
    int64_t from = first + 1 - m - k, letters = m + b.width + 1, before = max64(-from, 0);
    if (q->exact_start && !make_first_row(s, q, text, from, first + n, &b)) {
        for (int64_t i = 0; !known && i < n; i++) cost[i] = (int32_t)k + 1;
        return n;
    }
    prepare(s, q, wide);
    int64_t cells = wide ? 2 : 1; /* numbers of 16 bits in one */
    b.pattern = s->pattern + PAD * cells;
    int64_t there = min64(first + n - max64(from, 0), letters - before);
    s->text = grow(s->text, &s->text_cap, letters + 2 * STARTS_PAD, sizeof(int32_t));
    for (int64_t i = 0; i < min64(before, letters); i++) s->text[i] = NOTHING;
    if (there > 0) letter_bits(text + max64(from, 0), there, s->text + before);
    for (int64_t i = before + max64(there, 0); i < letters; i++) s->text[i] = NOTHING;
    if (wide) widen(s->text, letters + STARTS_PAD);
    b.text = s->text;
    b.out = s->out = grow(s->out, &s->out_cap, n * lanes, sizeof(int32_t));
    run(&b);
    for (int64_t i = 0; i < n; i++) {
        int64_t d = k + i, at = i * lanes + d / 2 % lanes, found;
        if (wide) {
            int32_t x;
            memcpy(&x, s->out + 2 * at, sizeof x);
            found = x;
        } else found = s->out[at];
        if (!known) cost[i] = (int32_t)(found >> bits);
        len[i * stride] = (int32_t)(q->exact_start + m + d - (b.width - 1 - (found & (b.one - 1))) + q->exact_end);
    }
    return n;
}

/* Letter by letter from the end to the start. */
int32_t starts_one(const Query *q, const uint8_t *text, int64_t end, int64_t k, int32_t *len) {
    const uint8_t *set = free_letters(q);
    int64_t m = free_count(q), width = 2 * k + 1;
    int32_t far = (int32_t)k + 1, best = far;
    if (!matches(q->set + q->m - q->exact_end, q->exact_end, text, end)) return far;
    end -= q->exact_end;
    /* cost[k + j - i]: of the last i free letters against the j letters of text before `end` */
    int32_t few[2 * STARTS_FEW + 1], *cost = k <= STARTS_FEW ? few : xmalloc((size_t)width * sizeof *cost);
    for (int64_t x = 0; x < width; x++) cost[x] = x < k || x - k > end ? far : (int32_t)(x - k);
    for (int64_t i = 1; i <= m; i++)
        for (int64_t x = 0; x < width; x++) {
            int64_t j = i + x - k;
            int32_t c = far;
            if (j >= 0 && j <= end) {
                if (j > 0) c = cost[x] + !(set[m - i] >> text[end - j] & 1);
                if (x + 1 < width && cost[x + 1] + 1 < c) c = cost[x + 1] + 1;
                if (x > 0 && cost[x - 1] + 1 < c) c = cost[x - 1] + 1;
            }
            cost[x] = c < far ? c : far;
        }
    for (int64_t x = 0; x < width; x++) {
        int64_t j = m + x - k;
        if (j < 0 || j > end || cost[x] >= best || !matches(q->set, q->exact_start, text, end - j)) continue;
        best = cost[x];
        *len = (int32_t)(q->exact_start + j + q->exact_end);
    }
    if (cost != few) xfree(cost);
    return best;
}

void starts_find(Starts *s, const Query *q, const uint8_t *text, int64_t first, int64_t n, const int32_t *cost, int32_t *len,
                 int64_t stride) {
    for (int64_t i = 0; i < n;) {
        int64_t done = s->level ? find_some(s, q, text, first + i, n - i, cost + i, len + i * stride, stride, 0, NULL) : 0;
        if (!done) {
            if (query_has_exact(q)) starts_one(q, text, first + i + 1, cost[i], &len[i * stride]);
            else len[i * stride] = (int32_t)query_length(q, text, first + i + 1, cost[i]);
            done = 1;
        }
        i += done;
    }
}

void starts_apply_exact(Starts *s, const Query *q, const uint8_t *text, int64_t from, int64_t n, int64_t k, int32_t *cost, int32_t *len) {
    const uint8_t *last = q->set + q->m - q->exact_end;
    for (int64_t i = from; i < n;) {
        if (cost[i] <= k && !matches(last, q->exact_end, text, i + 1)) cost[i] = (int32_t)k + 1;
        if (cost[i] > k) {
            i++;
            continue;
        }
        int64_t first = i, done;
        for (i++; i < n && cost[i] <= k && matches(last, q->exact_end, text, i + 1);) i++;
        for (; first < i; first += done) {
            done = s->level ? find_some(s, q, text, first, i - first, NULL, len + first, 1, k, cost + first) : 0;
            if (!done) cost[first] = starts_one(q, text, first + 1, k, &len[first]), done = 1;
        }
    }
}

void starts_init(Starts *s) { *s = (Starts){.level = cpu_level()}; }

void starts_free(Starts *s) {
    xfree(s->pattern);
    xfree(s->text);
    xfree(s->out);
    xfree(s->first_row);
    *s = (Starts){0};
}
