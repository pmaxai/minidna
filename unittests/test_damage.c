/* Damage in the index is noticed: the hits stay right. */
#include <stdio.h>
#include <string.h>
#include "genome.h"
#include "search.h"

static int64_t ends;
static void add_ends(void *ctx, int64_t pattern, const Hit *h, int64_t n) {
    (void)ctx, (void)pattern;
    for (int64_t i = 0; i < n; i++) ends = ends * 31 + h[i].end;
}

static int64_t search_with(const Genome *g, const Patterns *ps, int64_t k) {
    SearchOptions o = {.k = k, .threads = 1};
    ends = 0;
    return search(g, ps, &o, add_ends, NULL) ? ends : -1;
}

/* The table and the positions damaged at random right where the search looks.
 * Without errors only one word leads to the hit, so none can stand in for it. */
static int test_random(const Genome *g, const char *text, int64_t letters) {
    uint32_t *first = (uint32_t *)(uintptr_t)g->index.first, *pos = (uint32_t *)(uintptr_t)g->index.pos, x = 77;
    int64_t words = 1ll << 2 * g->index.letters;
    for (int round = 0; round < 4000; round++) {
        Patterns ps = {0};
        int64_t place = (x = x * 1103515245u + 12345u) % (letters - 40);
        if (!patterns_add(&ps, "p", text + place, 30, false)) return 1;
        int64_t want = search_with(g, &ps, 0);
        int64_t w = genome_word_first_high((uint32_t)genome_letters32(g->packed, (place + 3) / 4 * 4), g->index.letters);
        uint32_t old_first[3], old_pos;
        int64_t from = w < words - 2 ? w : words - 2, p = min64(first[w], g->index.count - 1);
        memcpy(old_first, first + from, sizeof old_first);
        old_pos = pos[p];
        x = x * 1103515245u + 12345u;
        uint32_t change = x >> 8 & 1 ? 1 : x >> 9;
        if (round % 3 == 0) first[w] += change;
        if (round % 3 == 1) first[w + 1] -= change;
        if (round % 3 == 2) first[w] += 1, first[w + 1] += 1, pos[p] ^= change;
        if (round % 4 == 3) memcpy(first + from, old_first, sizeof old_first); /* perhaps only the position */
        int64_t got = search_with(g, &ps, 0);
        memcpy(first + from, old_first, sizeof old_first);
        pos[p] = old_pos;
        patterns_free(&ps);
        if (got != want || !want) return printf("round %d: wanted %lld, got %lld\n", round, (long long)want, (long long)got), 1;
    }
    return 0;
}

int main(void) {
    enum { LETTERS = 400000, PLACE = 123456 };
    char *text = xmalloc(LETTERS + 4);
    uint32_t x = 9;
    memcpy(text, ">a\n", 3);
    for (int i = 0; i < LETTERS; i++) text[i + 3] = "ACGT"[(x = x * 1103515245u + 12345u) >> 20 & 3];
    Genome g = {0};
    Patterns ps = {0};
    if (!fasta_parse(&g, text, LETTERS + 3, "test") || !index_build(&g, 1) || !patterns_add(&ps, "p", text + 3 + PLACE, 40, false)) return 1;
    if (test_random(&g, text + 3, LETTERS)) return 1;
    int64_t want = search_with(&g, &ps, 2);
    uint32_t *pos = (uint32_t *)(uintptr_t)g.index.pos;
    int damaged = 0;
    /* every position within the hit now points a little further */
    for (int64_t i = 0; i < g.index.count; i++)
        if (index_number(&g.index, (uint32_t)i) >= PLACE / 4 && index_number(&g.index, (uint32_t)i) < (PLACE + 40) / 4) pos[i] += 5, damaged++;
    int64_t got = search_with(&g, &ps, 2);
    if (want != got || !want || damaged != 10) printf("wanted %lld, got %lld, %d damaged\n", (long long)want, (long long)got, damaged);
    patterns_free(&ps);
    genome_close(&g);
    xfree(text);
    return want != got || !want || damaged != 10;
}
