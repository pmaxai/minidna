/* starts.c against query_length, which finds one start at a time: random and
 * repetitive texts, all lengths of runs, pieces at the edges, letters like N,
 * on every kind of processor. */
#include "starts.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t state = 7;
static int below(int n) {
    state = state * 6364136223846793005u + 1442695040888963407u;
    return (int)((state >> 33) % (uint64_t)n);
}

int main(void) {
    static const char *const cpus[] = {"plain", "sse", "avx2", "avx512", "best"};
    enum { TEXT = 1500 };
    int64_t runs = 0;
    for (int round = 0; round < 6000; round++) {
        int m = 1 + below(round % 10 ? 100 : 600), n = 1 + below(round % 3 ? 2 * m + 40 : TEXT - 1), letters = 1 + below(4);
        if (n >= TEXT) n = TEXT;
        char pattern[601];
        uint8_t *text = malloc((size_t)n + STARTS_PAD); /* exactly, so that reading further is noticed */
        memset(text, 0, (size_t)n + STARTS_PAD);
        for (int i = 0; i < m; i++) pattern[i] = below(60) ? "ACGT"[below(letters)] : "RYNACGT"[below(7)];
        for (int i = 0; i < n; i++) text[i] = (uint8_t)(below(80) ? below(letters) : 4);
        /* the pattern with a few errors somewhere, also over the edges */
        for (int i = 0, at = below(n + m) - m; i < m; i++, at++) {
            char *c = strchr("ACGT", pattern[i]);
            if (at >= 0 && at < n && c) text[at] = (uint8_t)(c - "ACGT");
            if (!below(12)) at += below(3) - 1;
        }
        Patterns ps = {0};
        if (!patterns_add(&ps, "p", pattern, m, true)) return 1;
        Query q;
        query_make(&q, &ps.p[0], 0, below(2));
        int k = below(round % 2 ? m : m / 5 + 1);
        int32_t *cost = malloc((size_t)n * sizeof *cost), *len = malloc((size_t)n * 2 * sizeof *len);
        query_costs(&q, text, n, k, cost);
        setenv("MINIDNA_CPU", cpus[round % 5], 1);
        Starts s;
        starts_init(&s);
        for (int j = 0; j < n; j++) {
            int first = j;
            while (j < n && cost[j] <= k) j++;
            if (j == first) continue;
            runs++;
            starts_find(&s, &q, text, first, j - first, cost + first, len, 2);
            for (int i = first; i < j; i++) {
                int64_t want = query_length(&q, text, i + 1, cost[i]);
                if (len[2 * (i - first)] == want) continue;
                printf("round %d, %s: %d letters, %d errors, end %d of %d..%d: %d instead of %lld\n", round, cpus[round % 5], m, k, i, first, j,
                       len[2 * (i - first)], (long long)want);
                return 1;
            }
        }
        starts_free(&s);
        query_free(&q);
        patterns_free(&ps);
        free(text), free(cost), free(len);
    }
    printf("%lld runs of hits\n", (long long)runs);
    return runs < 1000;
}
