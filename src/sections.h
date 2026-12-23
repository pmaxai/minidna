/* A quick look at a place before the whole query is compared there: 8 to 16
 * letters next to the seed's part ("section") must match with at most k errors,
 * too. So few letters fit into 16 bits, and 32 places are compared at a time.
 * Hardly any place gets through where a word stands only by chance. */
#ifndef SECTIONS_H
#define SECTIONS_H
#include <stdbool.h>
#include <stdint.h>
#include "query.h"

enum { SECTION_LANES = 32, SECTION_LETTERS = 16, SECTIONS_MOST_ERRORS = 6 };

typedef struct {
    uint64_t match; /* 16 bits each for A, C, G, T: which letters of the section are that,
                       the last one on top, ones below the first */
    int32_t from;   /* the text to look at begins this far behind the query's start */
    uint16_t m;     /* letters */
    bool useful;    /* else: too few letters for so many errors */
} Section;

/* The section next to the letters [start, end) of the query, in which `errors` errors may be. */
Section section_make(const Query *q, int64_t start, int64_t end, int errors, int64_t k);

/* Whether so many letters say enough. */
bool section_helps(int64_t letters, int64_t k);

/* Bit i: the m[i] letters of match[i] may stand in the first n (at most 24) letters of text[i] with
 * at most k errors. */
uint32_t sections_compare(const uint64_t *match, const uint64_t *text, const uint16_t *m, int n, int k, int level);
/* What n has to be. */
static inline int section_text(int64_t k) { return SECTION_LETTERS + (int)k + 2; }
#endif
