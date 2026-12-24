/* Step 2 for many small windows at once: the distance table of Sellers (J. Algorithms 1980), a window in every lane
 * of a vector. A cell holds cost and start in one number (as in starts.c), so the last row tells both for every end,
 * and exact letters are only other prices in their rows.
 *
 * Only a band of the table is computed. A piece with at most k errors that lies in a window of n letters stays
 * between the diagonals -k and n - m + k: each letter that it goes further to one side costs an error. */
#ifndef CELLS_H
#define CELLS_H
#include <stdbool.h>
#include <stdint.h>
#include "genome.h"
#include "query.h"

enum { CELLS_LANES = 32, CELLS_ROWS = 1024, CELLS_BAND = 192, CELLS_START_BITS = 8 };
typedef int16_t CellRow[CELLS_LANES] __attribute__((aligned(64)));

/* Memory for a call; all 0 at first. */
typedef struct {
    int64_t m, start[2], end[2]; /* for which the prices were made */
    bool exact;
    /* a row's letters; prices for a changed one, for one more in the text behind it, for a missing one */
    CellRow letter[CELLS_ROWS + 16], other[CELLS_ROWS], more[CELLS_ROWS], fewer[CELLS_ROWS];
    CellRow text[CELLS_ROWS + CELLS_BAND + 16]; /* bits of the letters, moved up by k */
    CellRow row[CELLS_BAND + 1];     /* of the band, the row that is being computed */
    uint8_t bytes[CELLS_LANES][CELLS_ROWS + CELLS_BAND + 16];
    /* results: for the ends behind `first` letters and more */
    int64_t first;
    uint64_t hits[CELLS_LANES][CELLS_BAND / 64]; /* a bit for each end with a hit; its number stands in row */
} Cells;

typedef struct {
    const Query *q; /* NULL: nothing to do in this lane */
    int64_t from, n; /* letters of the genome */
} CellTask;

/* How many windows this processor does at once; 0: none. */
int cells_lanes(int level);
/* How many diagonals a window needs. */
static inline int64_t cells_band(int64_t m, int64_t n, int64_t k) { return n - m + 2 * k + 1; }
/* Whether a window can be done this way. */
static inline bool cells_fit(const Query *q, int64_t n, int64_t k) { return q->m <= CELLS_ROWS && cells_band(q->m, n, k) <= CELLS_BAND; }
/* About how many nanoseconds cells_find takes, however many lanes have something to do. */
double cells_time(int64_t m, int64_t n, int64_t k, int level);
/* All hits of these windows with at most k errors. The queries must have the same length, and all on
 * the same strand the same number of exact letters. */
void cells_find(Cells *c, const Genome *g, const CellTask *t, int64_t k, int level);
/* What was found for bit `at` of hits: how many letters of the window stand before the end, */
static inline int64_t cells_end(const Cells *c, int64_t at) { return c->first + at; }
/* the cost, and the length of the shortest piece with that cost. */
static inline int32_t cells_cost(const Cells *c, int lane, int64_t at) { return c->row[at][lane] >> CELLS_START_BITS; }
static inline int32_t cells_length(const Cells *c, int lane, int64_t at) {
    enum { START = (1 << CELLS_START_BITS) - 1 };
    return (int32_t)cells_end(c, at) - (START - (c->row[at][lane] & START));
}
#endif
