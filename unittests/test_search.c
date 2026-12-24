/* The same hits whatever the size of the pieces, the threads and the method.
 * tests/run.py compares the default with the reference search; its genomes are
 * too small to reach the borders between pieces, so they are made small here. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "genome.h"
#include "index.h"
#include "pattern.h"
#include "search.h"
#include "util.h"

static uint64_t seed = 12345;
static int64_t below(int64_t n) {
    seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
    return (int64_t)(seed % (uint64_t)n);
}

typedef struct {
    Hit *h;
    int64_t *pattern, n, cap, cap2;
} List;

static void collect(void *ctx, int64_t pattern, const Hit *h, int64_t n) {
    List *l = ctx;
    l->h = grow(l->h, &l->cap, l->n + n, sizeof *h);
    l->pattern = grow(l->pattern, &l->cap2, l->n + n, sizeof *l->pattern);
    memcpy(l->h + l->n, h, (size_t)n * sizeof *h);
    for (int64_t i = 0; i < n; i++) l->pattern[l->n + i] = pattern;
    l->n += n;
}

static bool same(const List *a, const List *b) {
    if (a->n != b->n) return false;
    for (int64_t i = 0; i < a->n; i++) {
        const Hit *x = &a->h[i], *y = &b->h[i];
        if (a->pattern[i] != b->pattern[i] || x->record != y->record || x->start != y->start || x->end != y->end ||
            x->cost != y->cost || x->strand != y->strand)
            return false;
    }
    return true;
}

/* random letters, or repeats of a short unit with a few changes, some N */
static char *make_fasta(int64_t n, char *text) {
    char *fa = xmalloc((size_t)n * 2 + 1000), *p = fa;
    int64_t at = 0;
    int kind = (int)below(3), unit = (int)below(12) + 1;
    for (int64_t i = 0; i < n; i++) {
        text[i] = kind && i >= unit && below(30) ? text[i - unit] : "ACGT"[below(4)];
        if (kind == 2 && !below(200)) kind = 0;
        if (!below(300)) text[i] = 'N';
    }
    for (int rec = 0; at < n; rec++) {
        p += sprintf(p, ">r%d\n", rec);
        int64_t len = rec == 4 ? n - at : below(n - at + 1);
        memcpy(p, text + at, (size_t)len);
        p += len, at += len;
        *p++ = '\n';
    }
    *p = 0;
    return fa;
}

static const char *const scans[] = {"seeds", "triples", "nibbles", "auto", "lanes", "planes", "planes", "bounds", "myers64"}, *const cpus[] = {"plain", "sse", "avx2", "avx512", "best"};
enum { SCANS = sizeof scans / sizeof *scans };

/* A genome without letters, and one that is shorter than the pattern: no hits with any method. */
static int nearly_empty(void) {
    int bad = 0;
    static const char *const texts[] = {">a\n", ">a\nAC\n>b\n"};
    Patterns ps = {0};
    if (!patterns_add(&ps, "q", "ACGTTGCAACGTAGGTCAGT", 20, false)) return 1;
    for (int t = 0; t < 2; t++)
        for (size_t scan = 0; scan < SCANS; scan++)
            for (size_t cpu = 0; cpu < sizeof cpus / sizeof *cpus; cpu++)
                for (int threads = 1; threads < 4; threads += 2) {
                    Genome g = {0};
                    List got = {0};
                    setenv("MINIDNA_SCAN", scans[scan], 1), setenv("MINIDNA_CPU", cpus[cpu], 1), setenv("MINIDNA_INDEX", t ? "always" : "none", 1);
                    if (!fasta_parse(&g, texts[t], (int64_t)strlen(texts[t]), "test") || !index_build(&g, 1)) return 1;
                    search(&g, &ps, &(SearchOptions){.k = 3, .all = true, .threads = threads}, collect, &got);
                    if (got.n) printf("%s %s: hits in a genome that is nearly empty\n", scans[scan], cpus[cpu]), bad = 1;
                    xfree(got.h), xfree(got.pattern);
                    genome_close(&g);
                }
    patterns_free(&ps);
    return bad;
}

int main(void) {
    int bad = nearly_empty();
    if (getenv("SEED")) seed = strtoull(getenv("SEED"), NULL, 10) * 2 + 1; /* other cases */
    for (int round = 0; round < 600 && !bad; round++) {
        int64_t n = 200 + below(3000);
        char *text = xcalloc((size_t)n + 200, 1), *fa = make_fasta(n, text);
        Genome g = {0};
        if (!fasta_parse(&g, fa, (int64_t)strlen(fa), "test")) return 1;
        if (!index_build(&g, 1)) return 1;
        Patterns ps = {0};
        int64_t m = below(4) ? 4 + below(60) : 65 + below(120);
        for (int i = 0; i < 3; i++) {
            char q[200];
            int64_t at = below(n - m + 1);
            for (int64_t j = 0; j < m; j++) q[j] = text[at + j] == 'N' || !below(15) ? "ACGT"[below(4)] : text[at + j];
            if (!patterns_add(&ps, "q", q, m, false)) return 1;
        }
        setenv("MINIDNA_SCAN", "myers64", 1), setenv("MINIDNA_INDEX", "none", 1);
        SearchOptions o = {.k = below(5) ? below(min64(m, 6)) : below(m), .all = below(2), .threads = 1};
        if (below(2)) { /* exact letters; fewer errors than letters between them */
            int64_t free = m - o.k - 1;
            o.exact_start = below(2) * below(min64(free, below(4) ? 6 : m) + 1);
            o.exact_end = below(2) * below(min64(free - o.exact_start, below(4) ? 6 : m) + 1);
        }
        setenv("MINIDNA_CPU", "plain", 1);
        List want = {0};
        search(&g, &ps, &o, collect, &want);
        for (int t = 0; t < 4; t++) {
            List got = {0};
            SearchOptions p = o;
            const char *scan = scans[below(SCANS)], *cpu = cpus[below(sizeof cpus / sizeof *cpus)];
            setenv("MINIDNA_SCAN", scan, 1), setenv("MINIDNA_CPU", cpu, 1);
            setenv("MINIDNA_INDEX", below(3) ? "none" : "always", 1);
            char words[32]; /* mostly a shape that is taken, else ignored */
            snprintf(words, sizeof words, "%d,%d", (int)below(14) + 1, below(2) ? 1 << below(7) : 4 * (int)below(17));
            if (below(2)) { /* with words next to exact letters, and perhaps no others */
                char more[8];
                snprintf(more, sizeof more, ",%d", (int)below(9) + 4);
                strcat(words, more);
                if (!below(3)) snprintf(words, sizeof words, "0,1%s", more);
            }
            if (!strcmp(scan, "bounds") && below(4)) snprintf(words, sizeof words, "%d,%d,%d", 6 + (int)below(2), 1 << below(3), (int)below(2));
            setenv("MINIDNA_WORDS", words, 1);
            p.piece = 1 + below(t % 2 ? 20 : 400);
            p.threads = 1 + (int)below(3);
            search(&g, &ps, &p, collect, &got);
            if (!same(&want, &got)) {
                printf("%s %s %s round %d: m %lld k %lld exact %lld %lld all %d piece %lld: %lld hits, wanted %lld\n", scan, cpu, words, round, (long long)m,
                       (long long)o.k, (long long)o.exact_start, (long long)o.exact_end, o.all, (long long)p.piece, (long long)got.n, (long long)want.n);
                bad = 1;
            }
            xfree(got.h), xfree(got.pattern);
        }
        xfree(want.h), xfree(want.pattern), xfree(text), xfree(fa);
        patterns_free(&ps);
        genome_close(&g);
    }
    return bad;
}
