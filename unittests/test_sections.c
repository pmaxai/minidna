/* sections_compare finds the same as query_costs, one letter at a time, with
 * the instructions of every processor. */
#include <stdio.h>
#include "query.h"
#include "sections.h"
#include "util.h"

static uint64_t seed = 4711;
static int64_t below(int64_t n) {
    seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
    return (int64_t)(seed % (uint64_t)n);
}

enum { MOST = 60, TEXT = 29 };

int main(void) {
    int64_t hits = 0, all = 0;
    for (int round = 0; round < 20000; round++) {
        int k = (int)below(SECTIONS_MOST_ERRORS + 1), n = TEXT;
        uint64_t match[SECTION_LANES], text[SECTION_LANES];
        uint16_t m[SECTION_LANES], errors[SECTION_LANES];
        uint32_t want = 0;
        for (int i = 0; i < SECTION_LANES; i++) {
            /* a query, and which of its letters are the seed's part */
            uint8_t set[MOST], code[TEXT];
            int length = 20 + (int)below(MOST - 20), start = (int)below(length), end = start + (int)below(length - start);
            for (int j = 0; j < length; j++) set[j] = (uint8_t)(below(20) ? 1 << below(4) : 1 + below(15));
            Query q;
            query_make(&q, &(Pattern){"x", length, set}, 0, 0);
            int in_part = (int)below(k < 2 ? k + 1 : 3), lo = (int)below(start + 1), hi = end + (int)below(length - end + 1);
            Section s = section_make(&q, start, end, in_part, lo, hi, k);
            if (!s.m) { /* finds itself everywhere */
                s = (Section){.match = ~0ull, .m = 1};
                want |= 1u << i;
            }
            bool useful = s.match != ~0ull;
            /* the letters that belong there, with some changes, or any */
            text[i] = 0;
            int64_t from = s.from + (useful ? below(in_part + k + 1) : 0), changes = below(k + 2);
            bool other = !below(4);
            for (int j = 0; j < TEXT; j++, from++) {
                bool inside = from >= 0 && from < length && !other;
                if (inside && below(12) < changes) from += below(3) - 1;
                int choice = inside && from >= 0 && from < length ? set[from] : 15;
                do code[j] = (uint8_t)below(4); while (!(choice >> code[j] & 1));
                if (inside && below(24) < changes) code[j] = (uint8_t)below(4);
                text[i] |= (uint64_t)code[j] << 2 * j;
            }
            match[i] = s.match, m[i] = s.m, errors[i] = s.errors;
            if (useful) {
                int first = hi - end >= start - lo ? end : start - s.m;
                Query part;
                query_make(&part, &(Pattern){"x", s.m, set + first}, 0, 0);
                int32_t cost[TEXT];
                query_costs(&part, code, n, k, cost);
                for (int j = 0; j < n; j++)
                    if (cost[j] <= s.errors) want |= 1u << i;
                query_free(&part);
                hits += want >> i & 1, all++;
            }
            query_free(&q);
        }
        for (int level = 0; level <= cpu_level(); level++) {
            uint32_t got = sections_compare(match, text, m, errors, n, level);
            if (got == want) continue;
            printf("round %d, level %d, %d errors: %x instead of %x\n", round, level, k, got, want);
            return 1;
        }
    }
    printf("%lld of %lld sections match\n", (long long)hits, (long long)all);
    return 0;
}
