/* The seeds of a scan whose words all have the same number of letters, found
 * by the word itself: a bit for every possible word tells whether there is a
 * seed for it, and how many bits are set before it is the seed's number. So
 * nothing has to be compared, unlike with buckets.h, but the bits take room
 * for all possible words. ranks_free frees the arrays. */
#ifndef RANKS_H
#define RANKS_H
#include "check.h"
#include "seeds.h"

enum { RANKS_LIST = 31, RANKS_END = 30 }; /* more letters than a word has */
enum { RANKS_MOST_LETTERS = 12, RANKS_MOST_PLACES = 1 << 12 }; /* places looked at together */

typedef struct {
    uint32_t *bits;   /* bit w: there is a seed with the word w */
    uint32_t *before; /* how many bits are set before every 64th one */
    SeedRef *seed;    /* by the rank of the word; if it has several, .letters is RANKS_LIST, and `lists` holds them */
    SeedRef *lists;   /* part of the same memory; begins at the entry that part and offset tell; .letters of the last one is RANKS_END */
    uint32_t mask, letters; /* of a word */
} Ranks;

/* Whether this is a good way for n seeds. */
bool ranks_fit(int64_t n, int letters);

/* From a list of at least one seed, all of `letters` letters, at most RANKS_MOST_LETTERS. May take the memory of list->s and
 * leave NULL there; the rest of the list stays. More threads are used from RANKS_WORTH seeds on. */
enum { RANKS_WORTH = 50000 };
Ranks ranks_make(Seeds *list, int letters, int threads);
void ranks_free(Ranks *r);

/* Hands every seed that stands at a letter from + place[0..n) to the checker, n <= RANKS_MOST_PLACES. */
void ranks_look_up(const Ranks *r, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n);
#endif
