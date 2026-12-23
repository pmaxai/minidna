/* query_costs for up to 8 pieces of text at once, with SIMD, for the many
 * small windows of queries of 65 to 256 letters; and a quick test for longer ones. */
#ifndef COSTS_H
#define COSTS_H
#include <stdbool.h>
#include <stdint.h>
#include "genome.h"
#include "query.h"

typedef struct {
    const Query *q;
    const uint8_t *text; /* n codes */
    int64_t n;
    int32_t *cost; /* n results, only written if `any` */
    bool any;      /* some cost is <= k */
} CostTask;

enum { COSTS_LANES = 8, COSTS_MOST_WORDS = 4, COSTS_MOST_LETTERS = 1024 };

/* Whether that is worth it for this query and length on this processor. */
bool costs_together(const Query *q, int64_t n, int level);
/* Up to COSTS_LANES tasks; all queries must have the same number of words. */
void costs_find(CostTask *t, int tasks, int64_t k, int level);

/* Whether a query longer than that certainly has no hit in the n letters of the
 * genome from `from` on: the best costs of its sections of 64 letters, each
 * somewhere there, already add up to more than k. Much faster than query_costs. */
bool costs_hopeless(const Query *q, const Genome *g, int64_t from, int64_t n, int64_t k, int level);
#endif
