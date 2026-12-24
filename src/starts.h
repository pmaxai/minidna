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
    int32_t *first_row; /* with exact letters at the start: what every diagonal begins with */
    int64_t pattern_cap, text_cap, out_cap, first_row_cap;
} Starts;

void starts_init(Starts *s);

/* Bytes that must be readable behind the text. */
enum { STARTS_PAD = 16 };

/* For the ends right behind text[first .. first+n), whose costs are given and
 * all <= k: len[i * stride] becomes the length of the shortest piece with that
 * cost. The same as query_length(q, text, first + i + 1, cost[i]) for each, or with exact letters
 * the shortest one that follows their rule. */
void starts_find(Starts *s, const Query *q, const uint8_t *text, int64_t first, int64_t n, const int32_t *cost, int32_t *len,
                 int64_t stride);

/* Turns the costs of a query with exact letters, as query_costs gives them for text[0..n), into those of
 * the rule: cost[from..n) becomes more than k where no piece with matching exact letters ends that has
 * at most k errors between them, and len[i] the length of the shortest one with that cost for all others. */
void starts_apply_exact(Starts *s, const Query *q, const uint8_t *text, int64_t from, int64_t n, int64_t k, int32_t *cost, int32_t *len);
/* The same for one end of a query with exact letters: the cost of the best piece that follows their rule and
 * ends right before text[end], or more than k; *len gets the length of the shortest one with it. */
int32_t starts_one(const Query *q, const uint8_t *text, int64_t end, int64_t k, int32_t *len);
enum { STARTS_FEW = 64 }; /* up to so many errors it allocates nothing */
void starts_free(Starts *s);
#endif
