/* A quick look at a place before the whole query is compared there: 8 to 16
 * letters next to the seed's part ("section") must match with at most k errors,
 * too. So few letters fit into 16 bits, and 32 places are compared at a time.
 * Hardly any place gets through where a word stands only by chance. The errors
 * that the word itself has are taken off (Seed.errors). */
#ifndef SECTIONS_H
#define SECTIONS_H
#include <stdbool.h>
#include <stdint.h>
#include "query.h"

enum { SECTION_LANES = 32, SECTION_LETTERS = 16, SECTIONS_MOST_ERRORS = 8 };

typedef struct {
    uint64_t match; /* 16 bits each for A, C, G, T: which letters of the section are that,
                       the last one on top, ones below the first */
    int32_t from;   /* the text to look at begins this far behind the query's start */
    uint16_t query : 15, exact : 1; /* exact: PartInfo.exact is not 0, and the words don't hold the whole part */
    uint8_t m;      /* letters; 0: no section, too few letters for so many errors */
    uint8_t errors; /* that may be in there and in the part together */
} Section;

/* The section next to the letters [start, end) of the query, inside of [lo, hi). In the part there may be
 * `errors` errors, and in all of [lo, hi) k. */
Section section_make(const Query *q, int64_t start, int64_t end, int errors, int64_t lo, int64_t hi, int64_t k);

/* The share of random places where so many letters stand with at most k errors, about. */
double chance_of(int64_t letters, int64_t k);

/* Bit i: the m[i] letters of match[i] may stand in the first n (at most 29) letters of text[i] with
 * at most errors[i] errors. */
uint32_t sections_compare(const uint64_t *match, const uint64_t *text, const uint16_t *m, const uint16_t *errors, int n, int level);
#endif
