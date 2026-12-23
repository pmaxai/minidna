/* query_costs for queries of more than 64 letters with SIMD: 4 or 8
 * neighbouring blocks of 64 rows of one query at once, in one piece of text. */
#ifndef WAVE_H
#define WAVE_H
#include <stdbool.h>
#include <stdint.h>
#include "query.h"

/* Whether it is faster than query_costs for this query on this processor. */
bool wave_fits(const Query *q, int level);
/* The same as query_costs, for every query and processor. */
void wave_costs(const Query *q, const uint8_t *text, int64_t n, int64_t k, int32_t *cost, int level);
/* About how long that takes, in nanoseconds, if there is one hit. */
double wave_time(const Query *q, int64_t n, int64_t k, int level);
#endif
