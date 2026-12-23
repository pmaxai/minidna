/* Writes a synthetic genome with the repeats of a mammal, which the random one
 * of tests/gen.c lacks: about 45% copies of a few hundred families (300 to 6000
 * letters, 2 to 25% changed, both strands), 3% short tandem repeats and runs
 * of A, long tandem arrays of a unit of 171 letters as in centromeres, and a
 * share of G and C that varies along the genome. All of it is invented.
 *   repeats SEED LETTERS RECORDS > genome.fa */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t state;
static uint64_t next(void) { /* splitmix64 */
    uint64_t z = (state += 0x9e3779b97f4a7c15u);
    z = (z ^ z >> 30) * 0xbf58476d1ce4e5b9u;
    z = (z ^ z >> 27) * 0x94d049bb133111ebu;
    return z ^ z >> 31;
}
static int64_t below(int64_t n) { return (int64_t)(next() % (uint64_t)n); }

enum { FAMILIES = 300, LONGEST = 6000 };
static char *out;
static int64_t at, size;
static void put(char c) { if (at < size) out[at++] = c; }

static char letter(int gc) { /* gc in percent */
    int strong = below(100) < gc;
    return (strong ? "CG" : "AT")[next() & 1];
}

static char other(char c) {
    for (;;) {
        char d = "ACGT"[next() & 3];
        if (d != c) return d;
    }
}

/* A copy with changed, lost and extra letters, on either strand. */
static void copy(const char *s, int64_t n, int64_t per_thousand, int minus) {
    static const char complement[] = {['A'] = 'T', ['C'] = 'G', ['G'] = 'C', ['T'] = 'A'};
    for (int64_t i = 0; i < n; i++) {
        char c = minus ? complement[(int)s[n - 1 - i]] : s[i];
        if (below(1000) >= per_thousand) { put(c); continue; }
        int64_t what = below(10);
        if (what < 8) put(other(c));
        else if (what == 8) put(c), put("ACGT"[next() & 3]);
    }
}

int main(int argc, char **argv) {
    if (argc != 4) return fprintf(stderr, "usage: repeats SEED LETTERS RECORDS\n"), 2;
    state = strtoull(argv[1], NULL, 10);
    size = atoll(argv[2]);
    int64_t records = atoll(argv[3]);
    out = malloc((size_t)size);
    if (!out || records < 1) return 2;
    static char family[FAMILIES][LONGEST];
    static int64_t length[FAMILIES], age[FAMILIES];
    for (int f = 0; f < FAMILIES; f++) {
        length[f] = f % 3 ? 300 + below(300) : 1000 + below(LONGEST - 1000);
        age[f] = 20 + below(230);
        for (int64_t i = 0; i < length[f]; i++) family[f][i] = letter(f % 3 ? 55 : 40);
        for (int64_t i = 1; f % 3 && i <= 25; i++) family[f][length[f] - i] = 'A'; /* the tail of a SINE */
    }
    int gc = 41;
    int64_t zone = 0;
    while (at < size) {
        if (at >= zone) gc = 35 + (int)below(20), zone = at + 100000 + below(400000);
        for (int64_t n = 200 + below(2400); n > 0; n--) put(letter(gc));
        int64_t what = below(100000);
        if (what < 88000) { /* the first families are the most frequent, as Alu is */
            int f = (int)(below(FAMILIES) * below(FAMILIES) / FAMILIES);
            int64_t n = f % 3 ? length[f] : 200 + below(length[f] - 200); /* long ones are mostly cut off */
            copy(family[f] + length[f] - n, n, age[f], (int)(next() & 1));
        } else if (what < 99990) {
            char unit[6];
            int64_t n = 1 + below(6);
            for (int i = 0; i < n; i++) unit[i] = letter(35);
            for (int64_t i = 20 + below(200); i > 0; i--) put(below(50) ? unit[i % n] : letter(50));
        } else {
            char unit[171];
            for (int i = 0; i < 171; i++) unit[i] = letter(38);
            for (int64_t i = 200 + below(3000); i > 0; i--) copy(unit, 171, 15, 0);
        }
    }
    for (int64_t r = 0; r < records; r++) {
        printf(">r%lld\n", (long long)r + 1);
        for (int64_t i = size / records * r, end = r == records - 1 ? size : size / records * (r + 1); i < end; i += 80)
            printf("%.*s\n", (int)(end - i < 80 ? end - i : 80), out + i);
    }
    return 0;
}
