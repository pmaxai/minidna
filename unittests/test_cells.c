/* cells.c against the slow way: query_costs and query_length, or starts_one with exact letters, for one end at a time. */
#include "cells.h"
#include "starts.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t state = 5;
static int below(int n) {
    state = state * 6364136223846793005u + 1442695040888963407u;
    return (int)((state >> 33) % (uint64_t)n);
}

enum { LETTERS = 4000, MOST = 300, TEXT = CELLS_ROWS + CELLS_BAND };

int main(void) {
    if (getenv("SEED")) state = strtoull(getenv("SEED"), NULL, 10) * 2 + 1; /* other cases */
    int64_t hits = 0, ends = 0;
    for (int round = 0; round < 90; round++) {
        static char text[LETTERS];
        int letters = 2 + below(3), rare = below(2) ? 40 : 2000;
        for (int i = 0; i < LETTERS; i++) text[i] = below(rare) ? "ACGT"[below(letters)] : 'N';
        const char *whole = text;
        size_t size = LETTERS;
        Genome g = {0};
        if (!texts_parse(&g, &whole, &size, 1)) return 1;
        /* all queries have the same length and the same number of exact letters, like those of one search */
        int m = 1 + below(below(3) ? 64 : MOST), k = below((int)min64(m, CELLS_BAND / 2 - 8)), exact = below(2) ? below((int)min64(m - k, 8)) : 0, start = below(exact + 1), end = exact - start;
        Query q[4];
        Patterns ps = {0};
        for (int i = 0; i < 4; i++) {
            char p[MOST];
            int from = below(LETTERS - 2 * m);
            for (int j = 0; j < m; j++, from++) {
                p[j] = text[from] == 'N' || !below(12) ? "ACGTNRY"[below(7)] : text[from];
                if (!below(25)) from += below(3) - 1, from = (int)max64(from, 0);
            }
            if (!patterns_add(&ps, "p", p, m, true)) return 1;
        }
        for (int i = 0; i < 4; i++) query_make(&q[i], &ps.p[i], i, i % 2), query_exact(&q[i], i % 2 ? end : start, i % 2 ? start : end);
        for (int level = 1; level <= cpu_level(); level++) {
            void *memory = xcalloc(1, sizeof(Cells) + 64);
            Cells *c = (Cells *)(void *)((char *)memory + (64 - (uintptr_t)memory % 64));
            for (int again = 0; again < 3; again++) {
                CellTask t[CELLS_LANES] = {{0}};
                const int lanes = cells_lanes(level);
                for (int i = 0; i < lanes; i++) {
                    /* mostly as long as those of a search */
                    int64_t n = below(5) ? m + below(2 * k + 1) : 1 + below((int)(CELLS_BAND + m - 2 * k - 1));
                    const int64_t most = CELLS_BAND + m - 2 * k - 1;
                    if (n > most || !below(5)) n = most;
                    if (below(5) || !i) t[i] = (CellTask){&q[below(4)], below((int)(LETTERS - n + 1)), n};
                }
                cells_find(c, &g, t, k, level);
                for (int i = 0; i < lanes; i++) {
                    if (!t[i].q) continue;
                    uint8_t code[TEXT + STARTS_PAD];
                    int32_t cost[TEXT];
                    genome_codes(&g, t[i].from, t[i].n, code);
                    query_costs(t[i].q, code, t[i].n, k, cost);
                    if (!cells_fit(t[i].q, t[i].n, k)) return printf("%d letters, %d errors: a window of %d is too long\n", m, k, (int)t[i].n), 1;
                    for (int64_t j = 0; j < t[i].n; j++) {
                        int32_t len = 0;
                        if (query_has_exact(t[i].q)) cost[j] = starts_one(t[i].q, code, j + 1, k, &len);
                        else if (cost[j] <= k) len = (int32_t)query_length(t[i].q, code, j + 1, cost[j]);
                        bool want = cost[j] <= k, got = false;
                        const int64_t at = j + 1 - c->first;
                        if (at >= 0 && at < CELLS_BAND) got = c->hits[i][at / 64] >> at % 64 & 1;
                        ends++, hits += want;
                        if (want == got && (!want || (cells_cost(c, i, at) == cost[j] && cells_length(c, i, at) == len))) continue;
                        printf("round %d, level %d, lane %d: %d letters, %d errors, %d + %d exact, end %d: %d errors, length %d instead of %d, %d\n", round, level, i, m, k, start, end,
                               (int)j, got ? cells_cost(c, i, at) : -1, got ? cells_length(c, i, at) : -1, want ? cost[j] : -1, len);
                        return 1;
                    }
                }
            }
            xfree(memory);
        }
        for (int i = 0; i < 4; i++) query_free(&q[i]);
        patterns_free(&ps);
        genome_close(&g);
    }
    printf("%lld hits at %lld ends\n", (long long)hits, (long long)ends);
    return hits < 1000;
}
