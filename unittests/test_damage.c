/* A damaged position in the index is noticed: the hits stay right. */
#include <stdio.h>
#include <string.h>
#include "genome.h"
#include "search.h"

static int64_t ends;
static void add_ends(void *ctx, int64_t pattern, const Hit *h, int64_t n) {
    (void)ctx, (void)pattern;
    for (int64_t i = 0; i < n; i++) ends = ends * 31 + h[i].end;
}

static int64_t search_with(const Genome *g, const Patterns *ps) {
    SearchOptions o = {.k = 2, .threads = 1};
    ends = 0;
    return search(g, ps, &o, add_ends, NULL) ? ends : -1;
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
    int64_t want = search_with(&g, &ps);
    uint32_t *pos = (uint32_t *)(uintptr_t)g.index.pos;
    int damaged = 0;
    /* every position within the hit now points a little further */
    for (int64_t i = 0; i < g.index.count; i++)
        if (pos[i] >= PLACE / 4 && pos[i] < (PLACE + 40) / 4) pos[i] += 5, damaged++;
    int64_t got = search_with(&g, &ps);
    if (want != got || !want || damaged != 10) printf("wanted %lld, got %lld, %d damaged\n", (long long)want, (long long)got, damaged);
    patterns_free(&ps);
    genome_close(&g);
    xfree(text);
    return want != got || !want || damaged != 10;
}
