/* First method: Myers' bit-parallel scan, any pattern length, one letter at a
 * time. Simple on purpose; the faster methods come next to it. */
#include "search.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) {
        fputs("error: out of memory\n", stderr);
        exit(3);
    }
    return p;
}

static void push(Hits *h, Hit x) {
    if (h->count == h->cap) {
        h->cap = h->cap * 2 + 16;
        h->hit = realloc(h->hit, (size_t)h->cap * sizeof *h->hit);
        if (!h->hit) {
            fputs("error: out of memory\n", stderr);
            exit(3);
        }
    }
    h->hit[h->count++] = x;
}

/* The largest start whose piece text[start..end) has distance `cost`: the
 * pattern compared backwards from `end`; d is scratch for m + 1 numbers. */
static int64_t find_start(const uint8_t *pat, int64_t m, const uint8_t *text, int64_t end, int64_t cost, int64_t *d) {
    for (int64_t i = 0; i <= m; i++) d[i] = i;
    for (int64_t j = 1; j <= end; j++) {
        uint8_t t = text[end - j];
        int64_t diag = d[0];
        d[0] = j;
        for (int64_t i = 1; i <= m; i++) {
            int64_t best = diag + (t > 3 || pat[m - i] != t);
            if (d[i] + 1 < best) best = d[i] + 1;
            if (d[i - 1] + 1 < best) best = d[i - 1] + 1;
            diag = d[i];
            d[i] = best;
        }
        if (d[m] == cost) return end - j;
    }
    return 0;
}

void search_text(const uint8_t *pat, int64_t m, const uint8_t *text, int64_t n, int64_t k, int all, Hits *out) {
    int64_t words = (m + 63) / 64;
    uint64_t *eq = xmalloc((size_t)words * 5 * sizeof *eq); /* eq[letter * words + w] */
    uint64_t *pv = xmalloc((size_t)words * sizeof *pv), *mv = xmalloc((size_t)words * sizeof *mv);
    int64_t *scratch = xmalloc((size_t)(m + 1) * sizeof *scratch);
    memset(eq, 0, (size_t)words * 5 * sizeof *eq);
    for (int64_t i = 0; i < m; i++) eq[pat[i] * words + i / 64] |= 1ull << (i % 64);
    for (int64_t w = 0; w < words; w++) {
        pv[w] = ~0ull;
        mv[w] = 0;
    }
    int top = (int)((m - 1) % 64);
    int64_t cost = m, run_end = -1, run_cost = 0; /* best of the open run */
    for (int64_t j = 0; j < n; j++) {
        const uint64_t *e = eq + text[j] * words;
        uint64_t pin = 0, min = 0; /* change entering a word from the one below */
        for (int64_t w = 0; w < words; w++) {
            uint64_t q = e[w], xv = q | mv[w];
            q |= min;
            uint64_t xh = (((q & pv[w]) + pv[w]) ^ pv[w]) | q;
            uint64_t ph = mv[w] | ~(xh | pv[w]), mh = pv[w] & xh;
            if (w == words - 1) cost += (int64_t)(ph >> top & 1) - (int64_t)(mh >> top & 1);
            uint64_t pout = ph >> 63, mout = mh >> 63;
            ph = ph << 1 | pin;
            mh = mh << 1 | min;
            pv[w] = mh | ~(xv | ph);
            mv[w] = ph & xv;
            pin = pout;
            min = mout;
        }
        if (cost <= k) {
            if (all) {
                push(out, (Hit){find_start(pat, m, text, j + 1, cost, scratch), j + 1, cost});
            } else if (run_end < 0 || cost < run_cost) {
                run_end = j + 1;
                run_cost = cost;
            }
        } else if (run_end >= 0) {
            push(out, (Hit){find_start(pat, m, text, run_end, run_cost, scratch), run_end, run_cost});
            run_end = -1;
        }
    }
    if (run_end >= 0) push(out, (Hit){find_start(pat, m, text, run_end, run_cost, scratch), run_end, run_cost});
    free(eq);
    free(pv);
    free(mv);
    free(scratch);
}
