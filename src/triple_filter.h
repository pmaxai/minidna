/* Looks for words of up to 12 letters that begin at a byte of the packed
 * genome (every 4th letter), 64 bytes at a time, like nibble_filter.h but with
 * three letters per look-up: AVX-512 VBMI (level 4) has a shuffle with tables of 64
 * entries. So a round takes 4 look-ups instead of 6, and each says more: many
 * more words, also of several queries, fit into one pass. */
#ifndef TRIPLE_FILTER_H
#define TRIPLE_FILTER_H
#include "word_groups.h"

enum { TRIPLES = 4 };

typedef struct {
    _Alignas(64) uint8_t table[MOST_ROUNDS][TRIPLES][64]; /* per value: the groups that have it there */
    int rounds;
} TripleFilter;

/* Nanoseconds per byte, for the cost model: whatever the number of rounds, for
 * a round, and for a place that passes. */
extern const double TRIPLE_FIXED, TRIPLE_ROUND, TRIPLE_PASSED;

/* For the words s[0..n); picks the best number of rounds for
 * looking at so many positions. Returns the expected
 * share of positions that pass by chance. */
double triple_filter_make(TripleFilter *f, const Seed *s, int64_t n, int64_t positions);

/* About that share, before the words are known: for `words` words of queries
 * cut into `parts` parts together. `chance`: that one of the words really
 * stands somewhere. `exact`: they come from parts without errors. */
double triple_filter_guess(double words, double chance, int64_t parts, bool exact, int rounds);

/* Looks at `count` bytes from `packed` on (a multiple of 64; 66 more must be
 * readable) and writes the numbers of those where a word may begin; `out`
 * needs room for count + 64. Returns how many. */
typedef int64_t (*TripleFilterFn)(const TripleFilter *f, const uint8_t *packed, int64_t count, uint16_t *out);
TripleFilterFn triple_filter(int cpu_level); /* fast only from level 4 on */
#endif
