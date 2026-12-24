/* Step 2 for many small windows at once: the plain distance table of Sellers (J. Algorithms 1980), a window in every lane
 * of a vector. A cell holds cost and start in one number (as in starts.c), so the last row tells both for every end,
 * and exact letters are only other prices in their rows. */
#ifndef CELLS_H
#define CELLS_H
#include <stdbool.h>
#include <stdint.h>
#include "genome.h"
#include "query.h"

enum { CELLS_LANES = 32, CELLS_LETTERS = 128, CELLS_ROWS = 64, CELLS_START_BITS = 8 };
typedef int16_t CellRow[CELLS_LANES] __attribute__((aligned(64)));

/* Kept from one call to the next, because the queries are mostly the same. All 0 at first. */
typedef struct {
    const Query *q[CELLS_LANES]; /* whose prices stand in this lane; must stay the same query while the pointer does */
    /* a row's letters; prices for a changed one, for one more in the text behind it, for a missing one */
    CellRow letter[CELLS_ROWS + 1], other[CELLS_ROWS + 1], more[CELLS_ROWS + 1], fewer[CELLS_ROWS + 1];
    CellRow text[CELLS_LETTERS]; /* bits of the letters */
    CellRow row[CELLS_ROWS + 1]; /* of the column that is being computed */
    /* results */
    CellRow last[CELLS_LETTERS];                      /* for the ends right behind each letter */
    uint64_t hits[CELLS_LANES][CELLS_LETTERS / 64];   /* a bit for each letter behind which a hit ends */
} Cells;

typedef struct {
    const Query *q; /* NULL: nothing to do in this lane */
    int64_t from, n; /* letters of the genome */
} CellTask;

/* How many windows this processor does at once; 0: none. */
int cells_lanes(int level);
/* Whether a window can be done this way. */
static inline bool cells_fit(const Query *q, int64_t n) { return q->m <= CELLS_ROWS && n <= CELLS_LETTERS; }
/* All hits of these windows with at most k errors. The queries must have the same length. */
void cells_find(Cells *c, const Genome *g, const CellTask *t, int64_t k, int level);
static inline int32_t cells_cost(const Cells *c, int lane, int64_t j) { return c->last[j][lane] >> CELLS_START_BITS; }
/* The length of the shortest piece with that cost. */
static inline int32_t cells_length(const Cells *c, int lane, int64_t j) { return (int32_t)j + 1 - ((1 << CELLS_START_BITS) - 1 - (c->last[j][lane] & ((1 << CELLS_START_BITS) - 1))); }
#endif
