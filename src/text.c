/* See text.h. */
#include "text.h"
#include "check.h"
#include "rows.h"
#include "genome.h"
#include "starts.h"
#include "util.h"
#include <string.h>

/* The strands that may have a hit, as bits: every lane looks at a part of the
 * packed text and the letters before it. Other letters count as A. */
static int look(const TextSearch *t, const uint8_t *packed, int64_t n) {
    int64_t m = t->q[0].m, before = m + t->k;
    int lanes = m <= 32 ? 16 : 8, each = lanes / t->strands, result = 0;
    int64_t part = (n + each - 1) / each;
    if (part < 8) part = 8; /* the lanes behind the text only see what stands for A there */
    const Rows *rows[16];
    int64_t at[16], errors[16];
    for (int i = 0; i < lanes; i++) {
        rows[i] = &t->q[i / each].rows;
        errors[i] = t->k;
        at[i] = min64(max64(i % each * part - before, 0), n);
    }
    uint32_t may = rows_compare(rows, at, errors, lanes, part + before, packed, t->level);
    for (int s = 0; s < t->strands; s++) result |= (may >> (s * each) & ((1u << each) - 1)) != 0 ? 1 << s : 0;
    return result;
}

/* The hits of one strand, one after the other. */
typedef struct {
    int32_t cost[TEXT_MOST];
    int64_t at; /* where to go on */
    Hit next;
    bool more;
} Strand;

static void advance(Strand *s, const TextSearch *t, const Query *q, const uint8_t *code, int64_t n) {
    int64_t j = s->at;
    while (j < n && s->cost[j] > t->k) j++;
    s->more = j < n;
    if (!s->more) return;
    int64_t best = j++;
    for (; !t->all && j < n && s->cost[j] <= t->k; j++)
        if (s->cost[j] < s->cost[best]) best = j;
    s->at = j;
    int32_t len = 0;
    if (query_has_exact(q)) starts_one(q, code, best + 1, s->cost[best], &len);
    else len = (int32_t)query_length(q, code, best + 1, s->cost[best]);
    s->next = (Hit){0, best + 1 - len, best + 1, s->cost[best], q->strand};
}

static TextResult find(const TextSearch *t, const char *text, int64_t n, int strands, TextHitFn fn, void *ctx) {
    uint8_t code[TEXT_MOST];
    Strand s[2];
    letters_codes(text, n, code);
    for (int i = 0; i < 2; i++) {
        s[i].at = 0;
        s[i].more = false;
        if (!(strands >> i & 1)) continue;
        query_costs(&t->q[i], code, n, t->k, s[i].cost);
        int32_t unused;
        for (int64_t j = 0; query_has_exact(&t->q[i]) && j < n; j++)
            if (s[i].cost[j] <= t->k) s[i].cost[j] = starts_one(&t->q[i], code, j + 1, t->k, &unused);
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
    if (t->q[0].words > 1 || n > TEXT_MOST) return TEXT_UNFIT;
    uint8_t packed[(TEXT_MOST + 2 * REACH) / 4 + 16];
    if (!letters_pack(text, n, packed, t->level)) return TEXT_UNFIT;
    if (n < t->q[0].m - t->k) return TEXT_DONE;
    memset(packed + (n + 3) / 4, 0, (REACH + REACH) / 4 + 8);
    int strands = look(t, packed, n);
    return strands ? find(t, text, n, strands, fn, ctx) : TEXT_DONE;
}
