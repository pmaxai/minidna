/* wave.c against query_costs, which does one block and letter after the other:
 * random and repetitive texts with pieces of the query, few and many errors,
 * lengths around multiples of 64 and 512, letters like N, on every kind of
 * processor. */
#include "wave.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>

static uint64_t state = 11;
static int below(int n) {
    state = state * 6364136223846793005u + 1442695040888963407u;
    return (int)((state >> 33) % (uint64_t)n);
}

int main(void) {
    int64_t hits = 0;
    for (int round = 0; round < 4000; round++) {
        int letters = 1 + below(4), m = 1 + below(round % 4 ? 700 : 3000), n = 1 + below(3 * m + 300);
        if (round % 5 == 0) m = 64 * (1 + below(20)) + below(3) - 1;
        int k = below(round % 3 ? m / 8 + 1 : round % 2 ? m / 3 + 1 : m);
        char *pattern = malloc((size_t)m);
        uint8_t *text = malloc((size_t)n);
        for (int i = 0; i < m; i++) pattern[i] = below(60) ? "ACGT"[below(letters)] : "RYNACGT"[below(7)];
        for (int i = 0; i < n; i++) text[i] = (uint8_t)(below(200) ? below(letters) : 4);
        /* pieces of the query with a few errors, also over the edges, and only the first or last part of it */
        for (int copies = below(4); copies > 0; copies--) {
            int from = below(3) ? 0 : below(m), to = below(3) ? m : from + below(m - from) + 1, rate = 3 + below(60);
            for (int i = from, at = below(n + m) - m; i < to; i++, at++) {
                int c = pattern[i] == 'A' ? 0 : pattern[i] == 'C' ? 1 : pattern[i] == 'G' ? 2 : 3;
                if (at >= 0 && at < n) text[at] = (uint8_t)c;
                if (!below(rate)) at += below(3) - 1;
            }
        }
        Patterns ps = {0};
        if (!patterns_add(&ps, "p", pattern, m, true)) return 1;
        Query q;
        query_make(&q, &ps.p[0], 0, below(2));
        int32_t *want = malloc((size_t)n * sizeof *want), *cost = malloc((size_t)n * sizeof *cost);
        query_costs(&q, text, n, k, want);
        for (int level = 0; level <= cpu_level(); level++) {
            if (level == 1 || level == 4) continue; /* the same code as below */
            wave_costs(&q, text, n, k, cost, level);
            for (int j = 0; j < n; j++) {
                hits += want[j] <= k;
                if (want[j] <= k ? cost[j] == want[j] : cost[j] > k) continue;
                printf("round %d, level %d: %d letters, %d errors, %d of %d: %d instead of %d\n", round, level, m, k, j, n, cost[j], want[j]);
                return 1;
            }
        }
        query_free(&q);
        patterns_free(&ps);
        free(pattern), free(text), free(want), free(cost);
    }
    printf("%lld hits\n", (long long)hits);
    return hits < 100000;
}
