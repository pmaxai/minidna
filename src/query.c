/* Myers' bit-parallel comparison, one letter at a time. See query.h. */
#include "query.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

void query_make(Query *q, const Pattern *p, int64_t number, int strand) {
    int64_t m = p->len, words = (m + 63) / 64;
    *q = (Query){.pattern = number, .strand = strand, .m = m, .words = words, .plain = true};
    q->set = xmalloc((size_t)m);
    q->eq = xcalloc((size_t)words * 10, sizeof *q->eq);
    q->back = q->eq + words * 5;
    for (int64_t i = 0; i < m; i++) q->set[i] = strand ? complement_set(p->set[m - 1 - i]) : p->set[i];
    for (int64_t i = 0; i < m; i++) {
        if (q->set[i] & (q->set[i] - 1)) q->plain = false;
        for (int c = 0; c < 4; c++) {
            if (q->set[i] >> c & 1) q->eq[c * words + i / 64] |= 1ull << (i % 64);
            if (q->set[m - 1 - i] >> c & 1) q->back[c * words + i / 64] |= 1ull << (i % 64);
        }
    }
}

void query_free(Query *q) {
    free(q->set);
    free(q->eq);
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

static Block *new_blocks(int64_t words, Block *few, int64_t n) {
    Block *b = words <= n ? few : xmalloc((size_t)words * sizeof *b);
    for (int64_t w = 0; w < words; w++) b[w] = (Block){~0ull, 0};
    return b;
}

void query_costs(const Query *q, const uint8_t *text, int64_t n, int32_t *cost) {
    int top = (int)((q->m - 1) % 64);
    int32_t now = (int32_t)q->m;
    if (q->words == 1) {
        Block b = {~0ull, 0};
        for (int64_t j = 0; j < n; j++) {
            unsigned carry = 0;
            now += step(&b, q->eq[text[j]], top, &carry);
            cost[j] = now;
        }
        return;
    }
    Block few[32], *b = new_blocks(q->words, few, 32);
    int64_t last = q->words - 1;
    for (int64_t j = 0; j < n; j++) {
        const uint64_t *eq = q->eq + text[j] * q->words;
        unsigned carry = 0;
        for (int64_t w = 0; w < last; w++) step(&b[w], eq[w], 63, &carry);
        now += step(&b[last], eq[last], top, &carry);
        cost[j] = now;
    }
    if (b != few) free(b);
}

int64_t query_length(const Query *q, const uint8_t *text, int64_t n, int64_t cost) {
    int top = (int)((q->m - 1) % 64);
    int64_t now = q->m, last = q->words - 1, len = 0;
    Block few[32], *b = new_blocks(q->words, few, 32);
    while (now != cost && len < n) {
        const uint64_t *eq = q->back + text[n - 1 - len] * q->words;
        unsigned carry = 1; /* the piece has to end here, so the row above counts up */
        for (int64_t w = 0; w < last; w++) step(&b[w], eq[w], 63, &carry);
        now += step(&b[last], eq[last], top, &carry);
        len++;
    }
    if (b != few) free(b);
    return len;
}
