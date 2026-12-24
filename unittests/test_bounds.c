/* bounds.c against the real costs: a place where a query lies with at most k errors must never be dropped, with
 * queries of the same length all kinds of processor must say the same, and few other places may be left. */
#include "anchors.h"
#include "bounds.h"
#include "genome.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { PLACES = 300, FIRST = 80, APART = 160, LETTERS = PLACES * APART, QUERIES = BOUNDS_QUERIES };
static uint8_t packed[LETTERS / 4 + PACKED_PAD];

static int letter(int64_t i) { return packed[i / 4] >> i % 4 * 2 & 3; }
static void set_letter(int64_t i, int c) { packed[i / 4] = (uint8_t)((packed[i / 4] & ~(3 << i % 4 * 2)) | c << i % 4 * 2); }

/* The errors of the letters between the exact ones, if they begin next to `place`, or up to `slack` letters before it, and may end anywhere. */
static int real_cost(const Query *q, int64_t place, int slack) {
    if (slack) return (int)min64(real_cost(q, place - slack, 0), real_cost(q, place, slack - 1));
    int m = (int)(q->m - q->exact_start - q->exact_end), row[64];
    for (int i = 0; i <= m; i++) row[i] = i;
    int best = m;
    for (int j = 1; j <= 2 * m; j++) {
        int c = letter(q->anchor.right ? place - j : place + j - 1), diagonal = row[0];
        row[0] = j;
        for (int i = 1; i <= m; i++) {
            int64_t at = q->anchor.right ? q->m - q->exact_end - i : q->exact_start + i - 1;
            int now = diagonal + !(q->set[at] >> c & 1);
            diagonal = row[i];
            row[i] = (int)min64(now, min64(row[i], row[i - 1]) + 1);
        }
        best = (int)min64(best, row[m]);
    }
    return best;
}

int main(void) {
    if (getenv("SEED")) srand((unsigned)strtoul(getenv("SEED"), NULL, 10) + 1); /* other cases */
    int64_t real = 0, passed = 0, all = 0;
    for (int round = 0; round < 30; round++) {
        for (int i = 0; i < LETTERS / 4; i++) packed[i] = (uint8_t)(rand() >> 5);
        int n = 1 + rand() % QUERIES, slack = rand() % 2 ? 0 : 3 >> rand() % 2, exact = slack ? 0 : 2 + rand() % 4, k = rand() % (BOUNDS_MOST_ERRORS + 1), same = rand() % 2 ? 0 : 1, few = rand() % 3;
        bool right = !slack && rand() % 2;
        int m0 = exact + k + 1 + rand() % (32 - exact - k);
        Patterns ps = {0};
        static Query q[QUERIES];
        const Query *list[QUERIES];
        for (int i = 0; i < n; i++) {
            char text[40];
            int m = same ? m0 : exact + k + 1 + rand() % (32 - exact - k);
            for (int j = 0; j < m; j++) text[j] = few ? "ACGT"[rand() >> 5 & 3] : "ACGTACGTACGTNRYSWKMBDHV"[rand() % 23];
            if (!patterns_add(&ps, "p", text, m, true)) return 1;
        }
        for (int i = 0; i < n; i++) query_make(&q[i], &ps.p[i], i, 0), query_exact(&q[i], right ? 0 : exact, right ? exact : 0), list[i] = &q[i];
        uint32_t place[PLACES + BOUNDS_ROOM];
        for (int p = 0; p < PLACES + BOUNDS_ROOM; p++) place[p] = (uint32_t)(FIRST + min64(p, PLACES - 1) * APART + p % 4 * (p < PLACES));
        for (int p = 0; p < PLACES; p += 2) { /* a query with some errors next to every second place */
            const Query *x = &q[rand() % n];
            int64_t open = x->m - exact, at = place[p] - (slack ? rand() % (slack + 1) : 0);
            for (int64_t j = 0; j < open; j++) {
                int64_t from = right ? x->m - exact - 1 - j : exact + j;
                if (k && rand() % (int)open < k) {
                    int kind = rand() % 3;
                    if (kind == 0) continue; /* missing in the text */
                    set_letter(right ? --at : at++, rand() >> 5 & 3);
                    if (kind == 2) j--; /* one more */
                    if (kind == 2 && llabs(at - (int64_t)place[p]) > 36) break;
                    continue;
                }
                set_letter(right ? --at : at++, __builtin_ctz(x->set[from]));
            }
        }
        static bool fits[PLACES][QUERIES];
        for (int p = 0; p < PLACES; p++)
            for (int i = 0; i < n; i++) fits[p][i] = real_cost(&q[i], place[p], slack) <= k;
        for (int letters = BOUNDS_LEAST_LETTERS; letters <= BOUNDS_MOST_LETTERS; letters++) for (int again = 0; again < 2; again++) {
            uint64_t want[PLACES] = {0};
            for (int level = 0; level <= cpu_level(); level++) {
                Bounds b = bounds_make(list, n, k, letters, slack, again, level);
                BoundsFound found[PLACES + 1];
                int64_t count = bounds_look(&b, packed, 0, place, PLACES, level, found);
                uint64_t got[PLACES] = {0};
                for (int64_t i = 0; i < count; i++) got[(found[i].place - FIRST) / APART] = found[i].queries;
                if (!level) memcpy(want, got, sizeof want);
                if (same && memcmp(want, got, sizeof want)) {
                    printf("round %d: level %d finds something else than level 0\n", round, level);
                    return 1;
                }
                bounds_free(&b);
                for (int p = 0; p < PLACES; p++) {
                    if (n < 64 && got[p] >> n) return printf("round %d: a query that does not exist\n", round), 1;
                    for (int i = 0; i < n; i++) {
                        bool fit = fits[p][i], may = got[p] >> i & 1;
                        if (fit && !may) {
                            printf("round %d: %d queries, %d errors, words of %d, level %d: query %d at place %d is lost\n", round, n, k, letters, level, i, p);
                            return 1;
                        }
                        if (!slack && k <= 4 && q[i].plain && q[i].m - exact >= 18) all++, real += fit, passed += may;
                    }
                }
            }
        }
        for (int i = 0; i < n; i++) query_free(&q[i]);
        patterns_free(&ps);
    }
    printf("%lld of %lld pairs of query and place pass, %lld fit\n", (long long)passed, (long long)all, (long long)real);
    return !real || passed > real + all / 500; /* one of 2700 by chance */
}
