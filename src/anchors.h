/* Exact letters of the queries (SPEC.md, "Exact letters") as anchors: a hit can
 * only be where they stand, for NGG at every 16th letter. So the words next to
 * them are only looked up there, and may have more errors than others. */
#ifndef ANCHORS_H
#define ANCHORS_H
#include <stdint.h>
#include "query.h"

/* Finds the anchor of a query with exact letters: its exact end or its exact start, whatever stands at fewer places. */
void anchor_choose(Query *q);
/* One for those of n queries whose anchors are at that side; .share is 0 if there are none. */
Anchor anchor_of(const Query *q, int64_t n, bool right);

/* Whether an anchor stands at one of the places [from, to) of a genome with so many letters; at its edges always true. */
bool anchor_near(const Anchor *a, const uint8_t *packed, int64_t letters, int64_t from, int64_t to);

/* Writes the places from + [0, count) where an anchor stands, minus `from`, and returns how many. `from` and
 * `count` are multiples of 64; `out` needs room for count + 64. */
int64_t anchors_find(const Anchor *a, const uint8_t *packed, int64_t from, int64_t count, int cpu_level, uint32_t *out);

/* Keeps the places where a word stands whose bit is set (ranks.h): it begins `shift` letters behind the place.
 * Returns how many are left. Room for 16 more places is needed. */
int64_t anchors_with_word(const uint32_t *bits, uint32_t mask, const uint8_t *packed, int64_t from, int64_t shift, uint32_t *place, int64_t n,
                          int cpu_level);
#endif
