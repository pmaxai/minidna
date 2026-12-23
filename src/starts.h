/* The starts of hits whose ends are neighbours, all in one pass. Finding them
 * one by one (query_length) repeats nearly the same work for every end. */
#ifndef STARTS_H
#define STARTS_H
#include <stdint.h>
#include "query.h"

/* What starts_find needs, prepared for one query. starts_init first;
 * starts_free frees what it owns. */
typedef struct {
    int level; /* cpu_level() */
    const Query *q; /* must stay the same query while the pointer does */
    int16_t *pattern, *text, *out; /* or pairs of them, if `wide`, that are numbers of 32 bits */
    bool wide;
    int64_t pattern_cap, text_cap, out_cap;
} Starts;

void starts_init(Starts *s);

/* Bytes that must be readable behind the text. */
enum { STARTS_PAD = 16 };

/* For the ends right behind text[first .. first+n), whose costs are given and
 * all <= k: len[i * stride] becomes the length of the shortest piece with that
 * cost. The same as query_length(q, text, first + i + 1, cost[i]) for each. */
void starts_find(Starts *s, const Query *q, const uint8_t *text, int64_t first, int64_t n, const int32_t *cost, int32_t *len,
                 int64_t stride);
void starts_free(Starts *s);
#endif
