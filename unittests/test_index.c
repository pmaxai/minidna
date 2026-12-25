/* The index: every position that has to be in it is there once, in order, with
 * the right letters behind its word; and searches with it find what a scan does,
 * with words of every length and next to long runs of N. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "genome.h"
#include "search.h"

static uint32_t x = 5;
static uint32_t next(void) { return (x = x * 1103515245u + 12345u) >> 12; }

static uint64_t sum;
static int64_t hits, all;
static void add_hits(void *ctx, int64_t pattern, const Hit *h, int64_t n) {
    (void)ctx;
    for (int64_t i = 0; i < n; i++) sum = sum * 31 + (uint64_t)(h[i].end * 7 + pattern), hits++, all++;
}

/* Random letters with copies of a piece, a tandem repeat and runs of N. */
static void make(char *text, int n) {
    for (int i = 0; i < n; i++) text[i] = "ACGT"[next() & 3];
    for (int r = 0; r < n / 2000; r++) {
        int from = (int)(next() % (uint32_t)(n - 300)), to = (int)(next() % (uint32_t)(n - 300));
        if (r % 4 == 0) memset(text + to, 'N', 20 + next() % 200);
        else if (r % 4 == 1) for (int i = 5; i < 300; i++) text[to + i] = text[to + i - 5];
        else memmove(text + to, text + from, 300);
    }
}

static int check_order(const Genome *g) {
    const Index *in = &g->index;
    uint8_t *seen = xcalloc((size_t)(g->letters / in->step + 1), 1);
    for (int64_t w = 0; w < 1ll << 2 * in->letters; w++)
        for (uint32_t i = in->first[w]; i < in->first[w + 1]; i++) {
            int64_t pos = (int64_t)index_number(in, i) * in->step;
            uint32_t word = genome_word_first_high((uint32_t)genome_letters32(g->packed, pos), in->letters + in->more);
            uint32_t behind = in->more ? in->pos[i] >> (32 - 2 * in->more) : 0;
            if (word != ((uint32_t)w << 2 * in->more | behind)) return printf("wrong letters at %lld\n", (long long)pos), 1;
            if (i > in->first[w] && in->pos[i] <= in->pos[i - 1]) return printf("not rising at %lld\n", (long long)pos), 1;
            if (seen[pos / in->step]++) return printf("twice: %lld\n", (long long)pos), 1;
        }
    /* what is left out lies in a run of N with all its letters */
    int64_t run = 0;
    for (int64_t pos = 0; pos < g->letters; pos += in->step) {
        while (run < g->runs && g->run[run].start + g->run[run].len <= pos) run++;
        bool only_n = run < g->runs && g->run[run].start <= pos && g->run[run].start + g->run[run].len >= pos + in->letters + in->more;
        if (!seen[pos / in->step] && !only_n) return printf("missing: %lld\n", (long long)pos), 1;
    }
    xfree(seen);
    return 0;
}

static int check_search(const Genome *g, const char *text, int n) {
    for (int round = 0; round < 60; round++) {
        Patterns ps = {0};
        int m = 12 + (int)(next() % 120), k = (int)(next() % (uint32_t)(m / 8 + 1));
        for (int p = 0; p < 3; p++) {
            char s[140];
            memcpy(s, text + next() % (uint32_t)(n - m), (size_t)m);
            for (int i = 0; i < m; i++) if (s[i] == 'N') s[i] = 'A';
            for (int e = 0; e < k; e++) s[next() % (uint32_t)m] = "ACGT"[next() & 3];
            if (!patterns_add(&ps, "p", s, m, false)) return 1;
        }
        SearchOptions o = {.k = k, .threads = 1 + round % 2, .all = true};
        uint64_t found[2];
        int64_t count[2];
        for (int i = 0; i < 2; i++) {
            setenv("MINIDNA_INDEX", i ? "always" : "none", 1);
            sum = hits = 0;
            if (!search(g, &ps, &o, add_hits, NULL)) return 1;
            found[i] = sum, count[i] = hits;
        }
        patterns_free(&ps);
        if (found[0] != found[1]) return printf("%d letters %d errors: %lld hits, with the index %lld\n", m, k, (long long)count[0], (long long)count[1]), 1;
    }
    return 0;
}

int main(void) {
    static const int sizes[] = {500, 5000, 70000, 300000, 1500000};
    const char *seed = getenv("SEED");
    if (seed) x = (uint32_t)strtoul(seed, NULL, 10) * 2654435761u + 5;
    for (int i = 0; i < 5; i++) {
        int n = sizes[i];
        char *text = xmalloc((size_t)n + 4);
        memcpy(text, ">a\n", 3);
        make(text + 3, n);
        Genome g = {0};
        if (!fasta_parse(&g, text, n + 3, "test") || !index_build(&g, 1 + i % 3)) return 1;
        printf("%d letters: words of %d, %d letters behind them\n", n, g.index.letters, g.index.more);
        if (check_order(&g) || check_search(&g, text + 3, n)) return 1;
        genome_close(&g);
        xfree(text);
    }
    printf("%lld hits, half of them with the index\n", (long long)all);
    return all == 0;
}
