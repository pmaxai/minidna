/* The inner loop of the seed scan: which positions of the genome hold a word
 * whose hash is marked in a bit table? In plain C, AVX2 and AVX-512.
 *
 * Every word marks two bits of the same entry (a "blocked" Bloom filter, Putze,
 * Sanders & Singler 2007): one load tells both. */
#ifndef WORD_FILTER_H
#define WORD_FILTER_H
#include <stdbool.h>
#include <stdint.h>

typedef struct {
    const uint8_t *packed; /* the genome's letters, see genome.h */
    int letters;           /* per word, up to 16; up to 14 for step 2, up to 13 for step 1 */
    int step;              /* 1, 2 or a multiple of 4: distance of the positions */
    const uint32_t *bits;  /* the table: word_bits() of bits[hash / 32] */
    int shift;             /* 32 - log2(size of the table in bits); 5 to 27 */
    bool often;            /* whether more than about one of 100 positions is found: changes only the speed */
} WordFilter;

#define WORD_HASH 0x9e3779b1u /* odd: word * WORD_HASH >> shift is the hash */

/* Looks at `count` positions from `from` on (from is a multiple of step and of
 * 4, count of 64). Writes the positions, minus `from`, in roughly rising
 * order; `out` needs room for count + 16. Returns how many. */
typedef int64_t (*WordFilterFn)(const WordFilter *f, int64_t from, int64_t count, uint32_t *out);
WordFilterFn word_filter(int cpu_level);

/* How many nanoseconds longer than on a fast processor this one takes per
 * position. The filter loads the table's entries with "gather" instructions,
 * and those are up to 5 times slower on Intel processors that need the fix
 * for the "Downfall" bug. So this is measured, in about a microsecond. */
double word_filter_delay(int cpu_level);

/* The two bits of a word (perhaps the same one). */
static inline uint32_t word_bits(uint32_t word, int shift) {
    uint32_t product = word * WORD_HASH;
    return 1u << (product >> shift) % 32 | 1u << (product >> (shift - 5)) % 32;
}

/* The word at any letter. */
static inline uint32_t word_mask(int letters) { return letters == 16 ? ~0u : (1u << 2 * letters) - 1; }
#endif
