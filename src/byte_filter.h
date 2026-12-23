/* Looks for words of up to 12 letters that begin at a byte of the packed
 * genome (every 4th letter), 64 bytes at a time.
 *
 * The words are shared out among 8 groups. For each of the 3 bytes of a word
 * and each of its 256 values, a table tells in which groups a word has this
 * value there. Where one group is left after all 3 bytes, one of its words may
 * stand. (The idea is that of "Teddy" in Hyperscan, Wang et al., NSDI 2019,
 * with whole bytes instead of halves.) */
#ifndef BYTE_FILTER_H
#define BYTE_FILTER_H
#include "seeds.h"

typedef struct {
    _Alignas(64) uint8_t groups[3][256];
} ByteFilter;

/* For the words s[0..n), all of the query q. Returns the expected share of
 * positions that pass by chance. */
double byte_filter_make(ByteFilter *f, const Seed *s, int64_t n, const Query *q);

/* Looks at `count` bytes from `packed` on (a multiple of 64; 66 more must be
 * readable) and writes the numbers of those where a word may begin; `out`
 * needs room for count + 64. Returns how many. */
typedef int64_t (*ByteFilterFn)(const ByteFilter *f, const uint8_t *packed, int64_t count, uint16_t *out);
ByteFilterFn byte_filter(void);
bool byte_filter_fast(void); /* whether this processor has the instructions (AVX-512 VBMI) */
#endif
