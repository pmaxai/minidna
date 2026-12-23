/* Looks for words of up to 12 letters that begin at a byte of the packed
 * genome (every 4th letter), 64 bytes at a time, like byte_filter.h but with
 * half bytes (nibbles, two letters each), which every processor with a byte
 * shuffle can look up 32 or 64 at a time.
 *
 * Half a byte says little when words differ in many ways, so the words are
 * shared out among up to 64 groups (word_groups.h), looked at in up to 8
 * rounds of 8. More
 * rounds take longer but let fewer places pass that are none. (The idea is
 * that of "Teddy" in Hyperscan, Wang et al., NSDI 2019, with more rounds.) */
#ifndef NIBBLE_FILTER_H
#define NIBBLE_FILTER_H
#include "word_groups.h"

typedef struct {
    int rounds;
    uint8_t half[MOST_ROUNDS][6][16]; /* per round, nibble of a word and value: the groups that have it there */
    uint64_t whole[3][256];                  /* the same for whole bytes and all rounds, for plain C */
} NibbleFilter;

/* Nanoseconds per byte on this processor, for the cost model. */
typedef struct {
    double fixed;  /* whatever the number of rounds */
    double round;  /* one more round */
    double passed; /* a place that passes */
} NibbleCosts;
NibbleCosts nibble_filter_costs(int cpu_level);

/* For the words s[0..n); picks the best number of rounds for
 * looking at so many positions. Returns the expected
 * share of positions that pass by chance. */
double nibble_filter_make(NibbleFilter *f, const Seed *s, int64_t n, int cpu_level, int64_t positions);

/* About that share, before the words are known. `chance`: that one of them
 * really stands somewhere. `exact`: they come from parts without errors, so
 * they have nothing in common. `parts`: in how many the query is cut. */
double nibble_filter_guess(double words, double chance, int parts, bool exact, int rounds);

/* Looks at `count` bytes from `packed` on (a multiple of 64; 66 more must be
 * readable) and writes the numbers of those where a word may begin; `out`
 * needs room for count + 64. Returns how many. */
typedef int64_t (*NibbleFilterFn)(const NibbleFilter *f, const uint8_t *packed, int64_t count, uint16_t *out);
NibbleFilterFn nibble_filter(int cpu_level);
#endif
