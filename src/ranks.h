/* The seeds of a scan whose words all have the same number of letters, found
 * by the word itself: a bit for every possible word tells whether there is a
 * seed for it, and how many bits are set before it is the seed's number. So
 * nothing has to be compared, unlike with buckets.h, but the bits take room
 * for all possible words. ranks_free frees the arrays. */
#ifndef RANKS_H
#define RANKS_H
#include "check.h"
#include "seeds.h"

enum { RANKS_MOST_LETTERS = 12, RANKS_MOST_PLACES = 1 << 12 }; /* places looked at together */

typedef struct {
    uint32_t *bits;   /* bit w: there is a seed with the word w */
    uint32_t *before; /* how many bits are set before every 64th one */
    Seed *seed;       /* the first one of every word, by rank; then all others; `next` leads through those of one word */
    uint32_t mask;    /* the letters of a word */
} Ranks;

/* Whether this is a good way for n seeds. */
bool ranks_fit(int64_t n, int letters);

/* From n > 0 seeds of `letters` letters, at most RANKS_MOST_LETTERS. */
Ranks ranks_make(const Seed *s, int64_t n, int letters);
void ranks_free(Ranks *r);

/* Hands every seed that stands at a letter from + place[0..n) to the checker, n <= RANKS_MOST_PLACES. */
void ranks_look_up(const Ranks *r, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n);
#endif
