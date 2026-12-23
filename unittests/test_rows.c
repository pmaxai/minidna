/* rows_compare finds the same as query_costs, one letter at a time, with the
 * instructions of every processor. */
#include <stdio.h>
#include <stdlib.h>
#include "genome.h"
#include "query.h"
#include "rows.h"
#include "util.h"

static uint64_t seed = 777;
static int64_t below(int64_t n) {
    seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
    return (int64_t)(seed % (uint64_t)n);
}

enum { LETTERS = 2000, QUERIES = 6, MOST = 64 };

/* A piece of the genome with some changes, and now and then a letter like N. */
static void make_pattern(uint8_t *set, int m, const uint8_t *code, int64_t from, int changes) {
    for (int i = 0; i < m; i++, from++) {
        set[i] = (uint8_t)(1 << code[from]);
        if (below(m) >= changes) continue;
        int kind = (int)below(4);
        if (kind == 0) set[i] = (uint8_t)(1 << below(4));
        if (kind == 1) from++;
        if (kind == 2) from--;
        if (kind == 3) set[i] = (uint8_t)(1 + below(15));
    }
}

int main(void) {
    int64_t hits = 0, all = 0;
    for (int round = 0; round < 20000; round++) {
        uint8_t code[LETTERS], *packed = xcalloc(1, LETTERS / 4 + PACKED_PAD);
        for (int i = 0; i < LETTERS; i++) code[i] = (uint8_t)below(4), packed[i / 4] |= (uint8_t)(code[i] << (i % 4 * 2));
        int lanes = round % 2 ? 16 : 8, most = lanes == 16 ? 32 : 64, k = (int)below(round % 7 ? 5 : 20);
        int64_t errors[16];
        Query q[QUERIES];
        int64_t from[QUERIES], longest = 0;
        for (int i = 0; i < QUERIES; i++) {
            uint8_t set[MOST];
            int m = k + 1 + (int)below(most - k);
            from[i] = 100 + below(LETTERS - 300);
            make_pattern(set, m, code, from[i], k + 1);
            query_make(&q[i], &(Pattern){"x", m, set}, i, 0);
            longest = max64(longest, m);
        }
        int64_t n = longest + below(2 * k + 1), at[16];
        const Rows *rows[16];
        uint32_t want = 0;
        bool alike = below(3) == 0;
        for (int i = 0; i < lanes; i++) {
            const int which = alike ? 0 : (int)below(QUERIES);
            rows[i] = &q[which].rows;
            at[i] = below(4) ? from[which] - below(k + 2) : below(LETTERS - 200);
            errors[i] = below(k + 1);
            int32_t cost[MOST * 2];
            query_costs(&q[which], code + at[i], n, k, cost);
            for (int64_t j = 0; j < n; j++)
                if (cost[j] <= errors[i]) want |= 1u << i;
        }
        for (int level = 0; level <= cpu_level(); level++) {
            uint32_t got = rows_compare(rows, at, errors, lanes, n, packed, level);
            if (got == want) continue;
            printf("round %d, level %d, %d lanes, %d errors, %d letters: %x instead of %x\n", round, level, lanes, k, (int)n, got, want);
            return 1;
        }
        hits += __builtin_popcount(want), all += lanes;
        for (int i = 0; i < QUERIES; i++) query_free(&q[i]);
        xfree(packed);
    }
    printf("%lld of %lld places match\n", (long long)hits, (long long)all);
    return 0;
}
