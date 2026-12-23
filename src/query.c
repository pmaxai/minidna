/* Myers' bit-parallel comparison, one letter at a time. See query.h. */
#include "query.h"
#include "anchors.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

/* The next 8 sets, or those left with zeros behind them. */
static uint64_t load8(const uint8_t *set, int64_t left) {
    uint64_t x = 0;
    if (left >= 8) memcpy(&x, set, 8);
    else memcpy(&x, set, (size_t)left);
    return x;
}

/* Bit c of each of 8 bytes, the first one lowest. */
static uint64_t column(uint64_t x, int c) { return (x >> c & 0x0101010101010101u) * 0x0102040810204080u >> 56; }

/* 8 sets with one letter each as 2 bits each. */
static uint16_t pack8(uint64_t x) {
    x = (x >> 1 & 0x0707070707070707u) - (x >> 3 & 0x0101010101010101u); /* 1 2 4 8 -> 0 1 2 3 */
    x &= 0x0303030303030303u;
    x = (x | x >> 6) & 0x000f000f000f000fu;
    x = (x | x >> 12) & 0x000000ff000000ffu;
    return (uint16_t)(x | x >> 24);
}

void query_make(Query *q, const Pattern *p, int64_t number, int strand) {
    int64_t m = p->len, words = (m + 63) / 64;
    *q = (Query){.pattern = number, .strand = strand, .m = m, .words = words, .plain = true};
    q->set = xmalloc((size_t)m);
    q->eq = xcalloc((size_t)words * 12 + 2, sizeof *q->eq); /* 2 more, because letters are read 9 bytes at a time */
    q->back = q->eq + words * 5;
    q->packed = (uint8_t *)(q->eq + words * 10);
    for (int64_t i = 0; i < m; i++) q->set[i] = strand ? complement_set(p->set[m - 1 - i]) : p->set[i];
    for (int64_t i = 0; i < m; i++)
        if (q->set[i] & (q->set[i] - 1)) q->plain = false;
    for (int64_t i = 0; i < m && !q->plain; i++) q->choices = (q->choices + (uint64_t)__builtin_popcount(q->set[i])) * 0x9e3779b97f4a7c15u;
    for (int64_t i = 0; i < m; i += 8) {
        int64_t left = m - i;
        uint64_t x = load8(q->set + i, left), y = load8(q->set + max64(left - 8, 0), left);
        y = __builtin_bswap64(left < 8 ? y << 8 * (8 - left) : y);
        for (int c = 0; c < 4; c++) {
            q->eq[c * words + i / 64] |= column(x, c) << (i % 64);
            q->back[c * words + i / 64] |= column(y, c) << (i % 64);
        }
        uint16_t letters = pack8(x);
        memcpy(q->packed + i / 4, &letters, 2);
    }
    q->rows.m = m;
    for (int c = 0; m <= 64 && c < 4; c++) q->rows.high[c] = m == 64 ? q->eq[c] : q->eq[c] << (64 - m) | ((1ull << (64 - m)) - 1);
}

void query_exact(Query *q, int64_t start, int64_t end) {
    q->exact_start = q->strand ? end : start;
    q->exact_end = q->strand ? start : end;
    if (query_has_exact(q)) anchor_choose(q);
}

void query_free(Query *q) {
    xfree(q->set);
    xfree(q->eq);
    *q = (Query){0};
}

typedef struct {
    uint64_t pv, mv; /* where a row's value is one more / one less than the row above */
} Block;

/* One text letter in one block. *in and *out are the change of the row above
 * the block and of its last row: bit 0 up, bit 1 down. Returns the change of
 * row `top`. */
static inline int step(Block *b, uint64_t eq, int top, unsigned *carry) {
    uint64_t up = *carry & 1, down = *carry >> 1;
    uint64_t xv = eq | b->mv;
    eq |= down;
    uint64_t xh = (((eq & b->pv) + b->pv) ^ b->pv) | eq;
    uint64_t ph = b->mv | ~(xh | b->pv), mh = b->pv & xh;
    int change = (int)(ph >> top & 1) - (int)(mh >> top & 1);
    *carry = (unsigned)(ph >> 63 | (mh >> 63) << 1);
    ph = ph << 1 | up;
    mh = mh << 1 | down;
    b->pv = mh | ~(xv | ph);
    b->mv = ph & xv;
    return change;
}

/* A column in blocks, of which only first..last are computed: the others
 * cannot hold a value of k or less (Ukkonen 1985; blocks as in Edlib's paper,
 * Sosic & Sikic 2017). */
typedef struct {
    Block *b;
    int64_t *low; /* the value in each block's last row (row m in the last block) */
    int64_t first, last;
} Column;

enum { FEW = 32 };

/* Row i starts at i. */
static Column new_column(const Query *q, int64_t k, Block *few, int64_t *few_low) {
    Column c = {few, few_low, 0, min64(k / 64, q->words - 1)};
    if (q->words > FEW) {
        c.b = xmalloc((size_t)q->words * (sizeof *c.b + sizeof *c.low));
        c.low = (int64_t *)(void *)(c.b + q->words);
    }
    for (int64_t w = 0; w <= c.last; w++) {
        c.b[w] = (Block){~0ull, 0};
        c.low[w] = min64((w + 1) * 64, q->m);
    }
    return c;
}

/* One text letter; `above` is the change of the row above, as in step(). */
static inline void next_column(Column *c, const Query *q, const uint64_t *eq, int64_t k, unsigned above) {
    unsigned carry = above;
    int64_t end = q->words - 1;
    int top = (int)((q->m - 1) % 64), change = 0;
    for (int64_t w = c->first; w <= c->last; w++) c->low[w] += change = step(&c->b[w], eq[w], w == end ? top : 63, &carry);
    /* the row below the last block can only come down to k from a k above or beside it */
    if (c->last < end && c->low[c->last] - change <= k && (eq[c->last + 1] & 1 || change < 0)) {
        int64_t before = c->low[c->last] - change;
        c->last++;
        c->b[c->last] = (Block){~0ull, 0};
        c->low[c->last] = before + (c->last == end ? q->m - end * 64 : 64);
        c->low[c->last] += step(&c->b[c->last], eq[c->last], c->last == end ? top : 63, &carry);
    } else {
        while (c->last > c->first && c->low[c->last] >= k + 64) c->last--;
    }
}

void query_costs(const Query *q, const uint8_t *text, int64_t n, int64_t k, int32_t *cost) {
    if (q->words == 1) { /* the same as step(), without anything above; the last row has the top bit */
        uint64_t pv = ~0ull << (64 - q->m), mv = 0, eq[5] = {q->rows.high[0], q->rows.high[1], q->rows.high[2], q->rows.high[3], 0};
        int32_t now = (int32_t)q->m;
        eq[4] = ~pv; /* the unused rows below always match, so they stay 0 */
        for (int64_t j = 0; j < n; j++) {
            uint64_t e = eq[text[j]], xv = e | mv;
            uint64_t xh = (((e & pv) + pv) ^ pv) | e;
            uint64_t ph = mv | ~(xh | pv), mh = pv & xh;
            now += (int32_t)(ph >> 63) - (int32_t)(mh >> 63);
            ph <<= 1;
            pv = mh << 1 | ~(xv | ph);
            mv = ph & xv;
            cost[j] = now;
        }
        return;
    }
    Block few[FEW];
    int64_t few_low[FEW];
    Column c = new_column(q, k, few, few_low);
    for (int64_t j = 0; j < n; j++) {
        next_column(&c, q, q->eq + text[j] * q->words, k, 0);
        cost[j] = c.last == q->words - 1 ? (int32_t)c.low[c.last] : INT32_MAX;
    }
    if (c.b != few) xfree(c.b);
}

/* The same for up to 64 letters. */
static int64_t short_length(const Query *q, const uint8_t *text, int64_t n, int64_t cost) {
    uint64_t pv = ~0ull, mv = 0;
    int top = (int)q->m - 1;
    int64_t now = q->m, len = 0;
    while (len < n && now != cost) {
        uint64_t e = q->back[text[n - 1 - len]], xv = e | mv;
        uint64_t xh = (((e & pv) + pv) ^ pv) | e;
        uint64_t ph = mv | ~(xh | pv), mh = pv & xh;
        now += (int64_t)(ph >> top & 1) - (int64_t)(mh >> top & 1);
        ph = ph << 1 | 1; /* the row above counts up */
        pv = mh << 1 | ~(xv | ph);
        mv = ph & xv;
        len++;
    }
    return len;
}

int64_t query_length(const Query *q, const uint8_t *text, int64_t n, int64_t cost) {
    if (q->words == 1) return short_length(q, text, n, cost);
    Block few[FEW];
    int64_t few_low[FEW], len = 0;
    Column c = new_column(q, cost, few, few_low);
    while (len < n) {
        /* the piece has to end here, so the row above counts up */
        next_column(&c, q, q->back + text[n - 1 - len] * q->words, cost, 1);
        len++;
        if (c.last == q->words - 1 && c.low[c.last] == cost) break;
        while (c.first < c.last && c.low[c.first] >= cost + 64) c.first++;
    }
    if (c.b != few) xfree(c.b);
    return len;
}
