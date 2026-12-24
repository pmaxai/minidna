/* Lower bounds for the errors of up to 64 queries at once, for places where one end of a hit is known (next to exact
 * letters, anchors.h).
 *
 * The text next to such a place is cut into three words. A table for each of them tells for every possible word and
 * every query how many errors the query needs there at least; if the three add up to more than k, nothing can be found.
 * One load gives the numbers for all queries, a byte each, so the time does not depend on how many words with errors
 * the queries have. Adding up smallest distances of words is the idea of Chang & Marr 1994, doing it for several
 * patterns in one register that of Fredriksson & Navarro 2004.
 *
 * New is the price for shifts. With missing or extra letters it is open where in the query the second word begins, and
 * if every table simply took the best case, shifts would cost nothing. So the word before a border gets a discount
 * for every shift at its end, and the one behind it pays the same amount: the sum for any real alignment does not
 * change, but words that only fit with different shifts become dear. That drops 20 times as many places.
 *
 * Where something is left, a second look with four shorter words asks again. Its borders lie elsewhere, so what one of
 * the two lets pass by chance the other one mostly drops: a third is left, for about the price of comparing one query. */
#ifndef BOUNDS_H
#define BOUNDS_H
#include "query.h"
#include <stddef.h>

enum { BOUNDS_WORDS = 3, BOUNDS_WORDS_AGAIN = 4, BOUNDS_QUERIES = 64, BOUNDS_LEAST_LETTERS = 6, BOUNDS_MOST_LETTERS = 7, BOUNDS_MOST_ERRORS = 10, BOUNDS_ROOM = 16 };

typedef struct {
    int letters;  /* per word: 6 or 7 */
    int width;    /* bytes per entry: 16, 32 or 64, one for each query */
    bool right;   /* the text ends with the last word, next to the exact letters */
    void *memory; /* of all tables */
    const uint8_t *table[BOUNDS_WORDS]; /* for the words in the order of the text; the sum of the three entries has its top bit where a query can't be found */
    const uint8_t *again[BOUNDS_WORDS_AGAIN]; /* for the second look, counted from the exact letters on; or all NULL */
} Bounds;

/* Tables for n <= BOUNDS_QUERIES queries, all with their exact letters on the same side or all without, and
 * k <= BOUNDS_MOST_ERRORS. The query begins (on that side) with the text, or up to `slack` letters before it.
 * `again`: with a second look. */
Bounds bounds_make(const Query *const *q, int n, int64_t k, int letters, int slack, bool again, int level);
void bounds_free(Bounds *b);
/* Bytes of the tables. */
size_t bounds_size(int width, int letters, bool again);

typedef struct {
    uint64_t queries; /* a bit for each that may be found */
    uint32_t place;
} BoundsFound;

/* About the share of random places where a query with so many letters (next to the exact ones) may be found, after one or both looks. */
double bounds_guess(double query_letters, int64_t k, int letters, int slack, bool again);

/* Looks at the texts next to the places from + place[0..n), behind them or, if the exact letters are on the right, before
 * them, and writes those where something may be found. No text may begin before the genome. `out` needs room for n + 1,
 * and behind the last place there have to be BOUNDS_ROOM more, any that exist, because their entries are fetched ahead. */
int64_t bounds_look(const Bounds *b, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n, int level, BoundsFound *out);
#endif
