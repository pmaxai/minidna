/* Every possible byte at every place of a line is read the same way whatever
 * instructions the processor has. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "genome.h"
#include "util.h"

static bool same(const Genome *a, const Genome *b) {
    if (a->letters != b->letters || a->records != b->records || a->runs != b->runs) return false;
    for (int64_t i = 0; i < a->records; i++)
        if (a->rec[i].start != b->rec[i].start || a->rec[i].len != b->rec[i].len) return false;
    for (int64_t i = 0; i < a->runs; i++)
        if (a->run[i].start != b->run[i].start || a->run[i].len != b->run[i].len || a->run[i].letter != b->run[i].letter) return false;
    return !memcmp(a->packed, b->packed, (size_t)(a->letters + 3) / 4);
}

/* The content as FASTA, or without the first 3 bytes as one text for the library. */
static Genome read_with(const char *cpu, const char *fa, size_t size, bool text) {
    Genome g = {0};
    const char *letters = fa + 3;
    size -= text ? 3 : 0;
    setenv("MINIDNA_CPU", cpu, 1);
    if (!(text ? texts_parse(&g, &letters, &size, 1) : fasta_parse(&g, fa, (int64_t)size, "test"))) exit(1);
    return g;
}

/* Longer pieces with all that a file may hold: lines of any length, both kinds
 * of line ends, empty lines, records, N, spaces. */
static int mixed_files(void) {
    enum { MOST = 1000 };
    static const char *const cpus[] = {"sse", "avx2", "avx512", "best"};
    static const char *const special[] = {"\n", "\r\n", "\n\n", "\n>x y\n", "N", "NNNNNNN", " ", "\n>\n", ">", "nR", "\r"};
    unsigned state = 1;
    for (int round = 0; round < 4000; round++) {
        char fa[MOST + 20] = ">r\n";
        size_t size = 3, most = 20 + (size_t)round % (MOST - 20);
        unsigned usual = round % 5 ? 0 : 11, every = 1 + (unsigned)round % 97; /* what comes between the letters, and how often */
        while (size < most) {
            state = state * 1103515245 + 12345;
            unsigned r = state >> 16;
            if (r % every) {
                fa[size++] = "ACGTacguTTGA"[r / 97 % 12];
                continue;
            }
            const char *s = special[r / 97 % (usual ? usual : 2)];
            memcpy(fa + size, s, strlen(s));
            size += strlen(s);
        }
        /* a block of exactly this size, so that the checking build notices reading behind it */
        char *exact = malloc(size);
        memcpy(exact, fa, size);
        for (int text = 0; text < 2; text++) {
            Genome plain = read_with("plain", exact, size, text);
            for (size_t c = 0; c < sizeof cpus / sizeof *cpus; c++) {
                Genome fast = read_with(cpus[c], exact, size, text);
                if (!same(&plain, &fast)) {
                    printf("round %d, %s, text %d: %lld and %lld letters\n", round, cpus[c], text, (long long)plain.letters,
                           (long long)fast.letters);
                    return 1;
                }
                genome_close(&fast);
            }
            genome_close(&plain);
        }
        free(exact);
    }
    return 0;
}

int main(void) {
    int bad = mixed_files();
    for (int byte = 0; byte < 256; byte++)
        for (int at = 0; at < 70 && !bad; at++)
            for (size_t size = 4 + (size_t)at; size < 140; size += 19) {
                char fa[140] = ">r\n";
                for (int i = 3; i < 140; i++) fa[i] = "ACGTacguTTGA"[(unsigned)(i * i * 7 + i / 3) % 12];
                fa[3 + at] = (char)byte;
                for (int text = 0; text < 2; text++) {
                    Genome plain = read_with("plain", fa, size, text), fast = read_with("best", fa, size, text);
                    int64_t letters = (int64_t)size - 3 - (strchr(" \t\r\n\v\f", byte) && byte ? 1 : 0);
                    if (!same(&plain, &fast) || (byte != '>' && plain.letters != letters)) {
                        printf("byte %d at %d of %d, text %d: %lld and %lld letters\n", byte, at, (int)size, text,
                               (long long)plain.letters, (long long)fast.letters);
                        bad = 1;
                    }
                    genome_close(&plain), genome_close(&fast);
                }
            }
    return bad;
}
