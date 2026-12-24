/* planes.c against query_costs, lane by lane: the same groups of columns with a hit. The text has many pieces like the query, so
 * that the number of rows that are computed goes up and down. */
#include "planes.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t state = 9;
static int below(int n) {
    state = state * 6364136223846793005u + 1442695040888963407u;
    return (int)((state >> 33) % (uint64_t)n);
}

enum { LETTERS = 60000, MOST = 400, LONG = 1 << 14, COLUMNS = 512 };

int main(void) {
    if (getenv("SEED")) state = strtoull(getenv("SEED"), NULL, 10) * 2 + 1; /* other cases */
    int64_t hits = 0, groups = 0;
    static char text[LETTERS];
    static uint8_t code[COLUMNS];
    static int32_t cost[COLUMNS];
    char *memory = xmalloc((size_t)(COLUMNS * 2 + COLUMNS / PLANES_GROUP) * PLANES_MOST_BYTES + PLANES_ALIGN);
    char *turned = memory + (PLANES_ALIGN - (uintptr_t)memory % PLANES_ALIGN) % PLANES_ALIGN, *hit = turned + COLUMNS * 2 * PLANES_MOST_BYTES;
    for (int round = 0; round < 400; round++) {
        const bool is_long = round % 40 == 0; /* then the columns are few, so hits need many errors */
        const int m = is_long ? COLUMNS + 1 + below(LONG - COLUMNS) : 1 + below(below(2) ? 40 : MOST);
        const int k = is_long ? m - 1 - below(COLUMNS / 2) : below(below(2) ? m : m / 4 + 1), often = 1 + below(2000);
        static char p[LONG];
        for (int i = 0; i < m; i++) p[i] = "ACGT"[below(4)];
        for (int i = 0; i < LETTERS;) {
            if (below(often)) {
                text[i++] = "ACGT"[below(4)];
                continue;
            }
            for (int j = below(m), end = j + below(m - j) + 1, rate = 2 + below(40); j < end && i < LETTERS; j++)
                if (below(rate)) text[i++] = p[j];
                else if (below(2)) text[i++] = "ACGT"[below(4)];
        }
        if (below(2)) p[below(m)] = "NRYS"[below(4)];
        const char *whole = text;
        size_t size = LETTERS;
        Genome g = {0};
        Patterns ps = {0};
        Query q;
        if (!texts_parse(&g, &whole, &size, 1) || !patterns_add(&ps, "p", p, m, true)) return 1;
        query_make(&q, &ps.p[0], 0, below(2));
        for (int level = 0; level <= cpu_level(); level++) {
            const int bytes = planes_bytes(level), lanes = 8 * bytes;
            const int64_t from = below(COLUMNS / PLANES_GROUP) * PLANES_GROUP, first = 4 * (below(200) - 100), apart = 4 * (1 + below(150));
            char *work = xmalloc((size_t)planes_memory(&q, level) + PLANES_ALIGN);
            planes_turn(&g, first, apart, COLUMNS, turned, level);
            planes_find(&q, k, turned, from, COLUMNS, hit, work + (PLANES_ALIGN - (uintptr_t)work % PLANES_ALIGN) % PLANES_ALIGN, level);
            for (int lane = 0; lane < lanes; lane++) {
                const int64_t at = first + lane * apart + from, outside = min64(max64(-at, 0), COLUMNS - from), n = min64(COLUMNS - from, max64(g.letters - at, 0));
                memset(code, 0, (size_t)outside);
                if (n > outside) genome_codes(&g, at + outside, n - outside, code + outside);
                query_costs(&q, code, n, k, cost);
                for (int64_t group = 0; (group + 1) * PLANES_GROUP <= n; group++) {
                    bool want = false;
                    for (int j = 0; j < PLANES_GROUP; j++) want |= cost[group * PLANES_GROUP + j] <= k;
                    const bool got = hit[group * bytes + lane / 8] >> lane % 8 & 1;
                    groups++, hits += want;
                    if (want == got) continue;
                    printf("round %d, level %d, lane %d, group %d: %d letters, %d errors: %s\n", round, level, lane, (int)group, m, k, got ? "no hit there" : "a hit is missing");
                    return 1;
                }
            }
            xfree(work);
        }
        query_free(&q);
        patterns_free(&ps);
        genome_close(&g);
    }
    xfree(memory);
    printf("%lld of %lld groups with hits\n", (long long)hits, (long long)groups);
    return hits < 1000;
}
