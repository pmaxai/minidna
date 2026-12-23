/* The seeds sorted by a hash of their words, for the scan methods: which ones
 * stand at a place of the genome? buckets_free frees the arrays. */
#ifndef BUCKETS_H
#define BUCKETS_H
#include "check.h"
#include "seeds.h"

enum { BUCKETS_MOST_PLACES = 1 << 12 }; /* looked at together */

typedef struct {
    Seed *seed;
    uint32_t *first; /* seeds with the hash h: first[h] .. first[h + 1] */
    uint32_t mask;   /* the letters that decide about the bucket */
    int shift;       /* 32 - log2(number of buckets) */
} Buckets;

/* From n > 0 seeds, sorted into 1 << bits buckets. */
Buckets buckets_make(const Seed *s, int64_t n, int bits);
void buckets_free(Buckets *b);

/* Hands every seed that stands at a letter from + place[0..n) to the checker, n <= BUCKETS_MOST_PLACES. */
void buckets_look_up(const Buckets *b, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n);
#endif
