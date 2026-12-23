/* anchors.c against looking at every place letter by letter, for all kinds of
 * processor, random sets of letters, both sides, and places at the edges. */
#include "anchors.h"
#include "genome.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { LETTERS = 64 * 60 };
static uint8_t packed[LETTERS / 4 + 2 * PACKED_PAD];

static int letter(int64_t i) { return packed[PACKED_PAD + i / 4] >> i % 4 * 2 & 3; } /* i >= 0 */

static bool stands(const Anchor *a, int64_t place) {
    for (int j = 0; j < a->sets; j++)
        if (place + a->at[j] < 0 || !(a->set[j] >> letter(place + a->at[j]) & 1)) return false;
    return true;
}

int main(void) {
    const uint8_t *text = packed + PACKED_PAD;
    int64_t all = 0, with_word = 0;
    for (int round = 0; round < 3000; round++) {
        if (round % 50 == 0)
            for (int i = 0; i < LETTERS / 4; i++) packed[PACKED_PAD + i] = (uint8_t)(rand() >> 5);
        /* a query with exact letters at one side or both */
        char letters[60];
        int m = 20 + rand() % 40, start = rand() % 12, end = rand() % 12;
        if (rand() % 2) *(rand() % 2 ? &start : &end) = 0;
        for (int i = 0; i < m; i++) letters[i] = "ACGTACGTNRYSWKMBDHV"[rand() % 19];
        Patterns ps = {0};
        if (!patterns_add(&ps, "p", letters, m, true)) return 1;
        Query q;
        query_make(&q, &ps.p[0], 0, rand() % 2);
        query_exact(&q, start, end);
        const Anchor *a = &q.anchor;
        for (int level = 0; level <= cpu_level() && a->sets; level++) {
            uint32_t place[LETTERS + 64];
            int64_t from = rand() % 2 ? 0 : 64 * (rand() % 50), count = min64(LETTERS - from, 64 * (1 + rand() % 60)), n = anchors_find(a, text, from, count, level, place), at = 0;
            for (int64_t i = from; i < from + count; i++) {
                bool there = stands(a, i);
                if (!there && at < n && place[at] == i - from && i < ANCHOR_MOST_SETS) there = true; /* before the genome anything may stand */
                if (there != (at < n && place[at] == i - from)) {
                    printf("round %d, level %d: place %lld wrong\n", round, level, (long long)i);
                    return 1;
                }
                at += there;
            }
            all += n;
            /* those with a word */
            int size = 4 + rand() % 9;
            int64_t shift = a->right ? -size : 0, kept = 0;
            uint32_t mask = (1u << 2 * size) - 1, want[LETTERS + 64], *bits = xcalloc((size_t)1 << (2 * size > 5 ? 2 * size - 5 : 0), 4);
            for (int64_t i = 0; i < n; i++) {
                if (from + shift + place[i] < 0) continue;
                uint32_t w = (uint32_t)genome_letters29(text, from + shift + place[i]) & mask;
                if (rand() % 3 == 0) bits[w / 32] |= 1u << w % 32;
            }
            for (int64_t i = 0; i < n; i++) {
                if (from + shift + place[i] < 0) continue;
                uint32_t w = (uint32_t)genome_letters29(text, from + shift + place[i]) & mask;
                if (bits[w / 32] >> w % 32 & 1) want[kept++] = place[i];
            }
            int64_t got = anchors_with_word(bits, mask, text, from, shift, place, n, level);
            if (got != kept || memcmp(place, want, (size_t)kept * sizeof *want)) {
                printf("round %d, level %d: words of %d letters wrong\n", round, level, size);
                return 1;
            }
            with_word += got;
            xfree(bits);
        }
        for (int i = 0; i < 20; i++) {
            int64_t from = ANCHOR_MOST_SETS + rand() % (LETTERS - 200), to = from + rand() % 70;
            bool there = false;
            for (int64_t j = from; j < to; j++) there |= stands(a, j);
            if (query_has_exact(&q) && there != anchor_near(a, text, LETTERS, from, to)) {
                printf("round %d: anchor_near(%lld, %lld) is wrong\n", round, (long long)from, (long long)to);
                return 1;
            }
        }
        query_free(&q);
        patterns_free(&ps);
    }
    printf("%lld anchors, %lld with a word\n", (long long)all, (long long)with_word);
    return !all || !with_word;
}
