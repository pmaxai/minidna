/* See align.h. Only the band of `cost` diagonals on both sides is computed.
 * Where the table of steps would get too large, the pattern is halved and the
 * place where the best alignment crosses the middle is found from both ends
 * (Hirschberg, CACM 1975). */
#include "align.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { TABLE = 1 << 24 }; /* most bytes for the steps */

static void finish(Cigar *c) {
    if (!c->times) return;
    c->text = grow(c->text, &c->cap, c->len + 24, 1);
    c->len += snprintf(c->text + c->len, 24, "%lld%c", (long long)c->times, c->open);
    c->times = 0;
}

static void add(Cigar *c, char what, int64_t times) {
    if (what != c->open) finish(c);
    c->open = what;
    c->times += times;
}

static int same(uint8_t set, uint8_t code) { return set >> code & 1; }

/* Two sequences read forwards (step 1) or backwards from their last letters (step -1). */
typedef struct {
    const uint8_t *set, *code;
    int64_t m, n;
    int step;
} Pair;

/* Row i of the table: d[c + j - i] = the distance of the first i letters of the
 * pattern and the first j of the genome, for |j - i| <= c; more than c counts as c + 1.
 * Computes rows 1..rows; steps, if not NULL, gets '=', 'X', 'I' or 'D' for each cell. */
static void band(const Pair *p, int64_t c, int64_t rows, int32_t *d, char *steps) {
    int64_t width = 2 * c + 1;
    int32_t far = (int32_t)c + 1;
    for (int64_t x = 0; x < width; x++) d[x] = x < c || x - c > p->n ? far : (int32_t)(x - c);
    for (int64_t i = 1; i <= rows; i++) {
        uint8_t set = p->set[(i - 1) * p->step];
        char *row = steps ? steps + i * width : NULL;
        for (int64_t x = 0; x < width; x++) {
            int64_t j = i + x - c;
            int32_t best = far;
            char how = 'X';
            if (j >= 0 && j <= p->n) {
                if (j > 0) {
                    int eq = same(set, p->code[(j - 1) * p->step]);
                    best = d[x] + !eq;
                    how = eq ? '=' : 'X';
                }
                if (x + 1 < width && d[x + 1] + 1 < best) best = d[x + 1] + 1, how = 'I';
                if (x > 0 && d[x - 1] + 1 < best) best = d[x - 1] + 1, how = 'D';
            }
            d[x] = best < far ? best : far;
            if (row) row[x] = how;
        }
    }
}

static void trace_back(Cigar *out, const Pair *p, int64_t c, const char *steps) {
    int64_t i = p->m, j = p->n, width = 2 * c + 1, count = 0;
    char *back = xmalloc((size_t)(p->m + p->n));
    while (i > 0 || j > 0) {
        char how = i ? steps[i * width + c + j - i] : 'D';
        back[count++] = how;
        i -= how != 'D';
        j -= how != 'I';
    }
    while (count) add(out, back[--count], 1);
    xfree(back);
}

static void solve(Cigar *out, const uint8_t *set, int64_t m, const uint8_t *code, int64_t n, int64_t c) {
    if (!m || !n || !c) {
        if (m && n) add(out, '=', m);
        else add(out, m ? 'I' : 'D', m + n);
        return;
    }
    Pair p = {set, code, m, n, 1};
    int64_t width = 2 * c + 1;
    int32_t *d = xmalloc((size_t)width * sizeof *d);
    if (m == 1 || (m + 1) * width <= TABLE) {
        char *steps = xmalloc((size_t)((m + 1) * width));
        band(&p, c, m, d, steps);
        trace_back(out, &p, c, steps);
        xfree(steps);
        xfree(d);
        return;
    }
    int64_t half = m / 2, x = 0;
    int32_t *e = xmalloc((size_t)width * sizeof *e);
    Pair q = {set + m - 1, code + n - 1, m, n, -1};
    band(&p, c, half, d, NULL);
    band(&q, c, m - half, e, NULL);
    /* the same cell from the other side: j letters before it, n - j behind */
    int64_t j = 0;
    for (; x < width; x++) {
        j = half + x - c;
        int64_t y = c + (n - j) - (m - half);
        if (j >= 0 && j <= n && y >= 0 && y < width && d[x] + e[y] == c) break;
    }
    int64_t first = d[x];
    xfree(d);
    xfree(e);
    solve(out, set, half, code, j, first);
    solve(out, set + half, m - half, code + j, n - j, c - first);
}

void align(Cigar *out, const uint8_t *set, int64_t m, const uint8_t *code, int64_t n, int64_t cost, int64_t start, int64_t end) {
    if (start) add(out, '=', start);
    solve(out, set + start, m - start - end, code + start, n - start - end, cost);
    if (end) add(out, '=', end);
    finish(out);
    out->text = grow(out->text, &out->cap, out->len + 1, 1);
    out->text[out->len] = 0;
}
