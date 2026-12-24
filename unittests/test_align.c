/* align.c: random alignments have the right cost, also those with so many errors that they need the halving. */
#include <stdio.h>
#include <stdlib.h>
#include "align.h"
#include "util.h"

static uint32_t seed = 7;
static int below(int n) { return (int)((seed = seed * 1103515245u + 12345u) >> 8) % n; }

/* plain edit distance in two rows */
static int64_t distance(const uint8_t *set, int64_t m, const uint8_t *code, int64_t n) {
    int32_t *d = xmalloc((size_t)(n + 1) * sizeof *d);
    for (int64_t j = 0; j <= n; j++) d[j] = (int32_t)j;
    for (int64_t i = 1; i <= m; i++) {
        int32_t diagonal = d[0];
        d[0] = (int32_t)i;
        for (int64_t j = 1; j <= n; j++) {
            int32_t best = diagonal + !(set[i - 1] >> code[j - 1] & 1);
            diagonal = d[j];
            if (d[j] + 1 < best) best = d[j] + 1;
            if (d[j - 1] + 1 < best) best = d[j - 1] + 1;
            d[j] = best;
        }
    }
    int64_t result = d[n];
    xfree(d);
    return result;
}

static bool right(const char *cigar, const uint8_t *set, int64_t m, const uint8_t *code, int64_t n, int64_t cost) {
    int64_t i = 0, j = 0, c = 0;
    while (*cigar) {
        char *end;
        long times = strtol(cigar, &end, 10);
        for (; times > 0; times--) {
            if ((*end == '=' || *end == 'X') && (i >= m || j >= n || (set[i] >> code[j] & 1) != (*end == '='))) return false;
            i += *end != 'D', j += *end != 'I', c += *end != '=';
        }
        cigar = end + 1;
    }
    return i == m && j == n && c == cost;
}

int main(void) {
    int bad = 0;
    int64_t most = 0;
    for (int round = 0; round < 3008; round++) {
        int64_t m = round < 2000 ? 1 + below(60) : round < 3000 ? 1 + below(400) : 6000 + below(3000), n = 0;
        uint8_t *set = xmalloc((size_t)m), *code = xmalloc((size_t)m * 2 + 10);
        int rate = 1 + below(9);
        for (int64_t i = 0; i < m; i++) {
            int c = below(4);
            set[i] = (uint8_t)(1 << c | (below(9) ? 0 : below(16)));
            if (below(10) < rate) {
                int what = below(3);
                if (what == 0) code[n++] = (uint8_t)below(5);
                if (what == 1) code[n++] = (uint8_t)below(4), code[n++] = (uint8_t)c;
            } else {
                code[n++] = (uint8_t)c;
            }
        }
        int64_t cost = distance(set, m, code, n);
        most = max64(most, cost);
        Cigar out = {0};
        align(&out, set, m, code, n, cost, 0, 0);
        if (!right(out.text, set, m, code, n, cost)) bad = 1, printf("round %d: m %lld wrong\n", round, (long long)m);
        xfree(out.text), xfree(set), xfree(code);
    }
    for (int64_t m = 1; m < 6; m++) { /* halved down to single letters */
        uint8_t set[5] = {4, 1, 2, 8, 4}, code[3000];
        for (int i = 0; i < 3000; i++) code[i] = m % 2 && i == 1700 ? 2 : 4;
        const int64_t cost = distance(set, m, code, 3000);
        Cigar out = {0};
        align(&out, set, m, code, 3000, cost, 0, 0);
        if (!right(out.text, set, m, code, 3000, cost)) bad = 1, printf("%lld letters in 3000 wrong\n", (long long)m);
        xfree(out.text);
    }
    if (most <= 2000) bad = 1, printf("no more than %lld errors\n", (long long)most);
    return bad;
}
