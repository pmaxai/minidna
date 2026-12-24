/* ranks.c hands on exactly the seeds that stand at a place, also when many have
 * the same word, and its bits work as the table of every word filter. */
#include "check.h"
#include "ranks.h"
#include "util.h"
#include "word_filter.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { LETTERS = 1024, PADDED = LETTERS / 4 + 256, MOST = 220000 }; /* so many that they are shared out in groups, also on one thread */

static uint32_t word_at(const uint8_t *packed, int64_t at, int letters) { return (uint32_t)genome_letters29(packed, at) & word_mask(letters); }

static bool test(int letters, int n, int kinds, uint32_t places) {
    static uint8_t packed[PADDED];
    static Seed s[MOST];
    static int count[MOST];
    static Section section[MOST]; /* only fetched ahead */
    const Seeds seeds = {.section = section};
    for (int i = 0; i < PADDED; i++) packed[i] = (uint8_t)rand();
    for (int i = 0; i < n; i++) { /* half of the words are in the genome, `kinds` make them repeat */
        int kind = rand() % kinds;
        uint32_t word = kind % 2 ? word_at(packed, kind * 7 % LETTERS, letters) : (uint32_t)kind * 2654435761u & word_mask(letters);
        s[i] = (Seed){word, {.part = (uint32_t)i, .letters = (uint32_t)letters & 31}};
    }
    Seeds list = {.s = memcpy(xmalloc(sizeof s), s, sizeof s), .count = n, .cap = MOST}; /* which may become a part of r */
    Ranks r = ranks_make(&list, letters, 1 + rand() % 5);
    xfree(list.s);
    Genome g = {.packed = packed, .letters = LETTERS};
    bool right = true;
    for (int step = 1; step <= 4; step *= 2)
        for (int level = 0; level <= cpu_level(); level++) {
            uint32_t found[LETTERS + 16];
            WordFilter f = {.packed = packed, .letters = letters, .step = step, .bits = r.bits, .factor = 1};
            int64_t hits = word_filter(level, false)(&f, 0, LETTERS / step, found), next = 0, expected = 0;
            for (int64_t i = 0; i < LETTERS; i += step) expected += r.bits[word_at(packed, i, letters) / 32] >> word_at(packed, i, letters) % 32 & 1;
            for (int64_t i = 0; i < hits; i++) next += r.bits[word_at(packed, found[i], letters) / 32] >> word_at(packed, found[i], letters) % 32 & 1;
            right &= hits == expected && next == expected;
        }
    for (uint32_t place = 0; place < places; place++) {
        /* with no more than fit into the checker's list, nothing is looked at yet */
        Checker c = {.g = &g, .seeds = &seeds};
        int here = 0;
        for (int i = 0; i < n; i++) count[i] = 0, here += s[i].word == word_at(packed, place, letters);
        if (here >= CHECK_BUFFER) continue;
        ranks_look_up(&r, &c, packed, 0, &place, 1);
        for (int i = 0; i < c.waiting; i++) count[c.ref[i].part]++, right &= c.pos[i] == place && c.ref[i].letters == (uint32_t)letters;
        for (int i = 0; i < n; i++) right &= count[i] == (s[i].word == word_at(packed, place, letters));
    }
    ranks_free(&r);
    if (!right) printf("%d letters, %d seeds, %d kinds: wrong\n", letters, n, kinds);
    return right;
}

int main(void) {
    bool right = true;
    for (int letters = 1; letters <= RANKS_MOST_LETTERS; letters++)
        for (int kinds = 1; kinds <= 4000; kinds *= 20) right &= test(letters, letters < 3 ? 100 : 1 + rand() % 3000, kinds, LETTERS);
    for (int i = 0; i < 8; i++) right &= test(7 + rand() % 6, i % 2 ? MOST : 50000 + rand() % (MOST - 50000), 1 << (12 + i), 100);
    return right ? 0 : 1;
}
