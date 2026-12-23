/* A query is one pattern on one strand, prepared for searching. For the minus
 * strand it holds the reverse complement, so the text is always read forwards.
 * The bit masks are those of Myers' algorithm (JACM 1999), in blocks of 64
 * rows. Query owns its arrays; query_free frees them. */
#ifndef QUERY_H
#define QUERY_H
#include <stdint.h>
#include "pattern.h"

/* Up to 64 letters to look for: eq moved up so that the last letter has the top bit, ones below. */
typedef struct {
    uint64_t high[4];
    int64_t m;
} Rows;

/* Exact letters as an anchor, see anchors.h. */
enum { ANCHOR_MOST_SETS = 8 }; /* of more exact letters only those next to the others are looked at */

/* What has to stand at an anchor, for all queries together. Its place is the letter next to the ones that need
 * not be exact: the first letter of an exact end, but the first one behind an exact start. */
typedef struct {
    int sets;
    int8_t at[ANCHOR_MOST_SETS]; /* how many letters behind the place; letters that fit everything are left out */
    uint8_t set[ANCHOR_MOST_SETS];
    double share; /* of the places in a random text */
    bool right;   /* an exact end, not an exact start */
} Anchor;

typedef struct {
    int64_t pattern; /* number of the pattern */
    int strand;      /* 0: +, 1: - */
    int64_t m;       /* letters */
    uint8_t *set;    /* per letter, see pattern.h */
    bool plain;      /* only A, C, G, T: every set has one letter */
    int64_t exact_start, exact_end; /* so many first and last letters (of this strand) must match without any error */
    Anchor anchor;   /* those that stand at fewer places, the first or the last ones */
    uint64_t choices; /* a hash of how many letters each set has; 0 if plain */
    int64_t words;   /* (m + 63) / 64 */
    uint64_t *eq;    /* eq[code * words + w], code 0-4; bit i: letter i matches */
    Rows rows;       /* up to 64 letters */
    uint64_t *back;  /* the same for the query read backwards */
    uint8_t *packed; /* the letters like those of a genome (genome.h); wrong where a set has several */
} Query;

void query_make(Query *q, const Pattern *p, int64_t number, int strand);
/* Exact letters at the start and the end of the pattern (SPEC.md, "Exact letters"). Only starts.h
 * knows this rule; the costs and lengths of this module are those without it, which are never higher. */
void query_exact(Query *q, int64_t start, int64_t end);
static inline bool query_has_exact(const Query *q) { return q->exact_start + q->exact_end > 0; }
void query_free(Query *q);

/* cost[j] = the smallest edit distance of the query to a piece of text that
 * ends right behind text[j] (and starts anywhere in text). Codes 0-4.
 * Only exact up to k; above, it is any number larger than k. */
void query_costs(const Query *q, const uint8_t *text, int64_t n, int64_t k, int32_t *cost);
/* The shortest piece text[n-len, n) with exactly this distance, which must
 * exist: returns len. */
int64_t query_length(const Query *q, const uint8_t *text, int64_t n, int64_t cost);
#endif
