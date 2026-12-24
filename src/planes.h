/* The distance table computed with one bit per lane, so 128 to 512 pieces of the genome at once, for one query of any
 * length. Myers' algorithm (JACM 1999) keeps the differences between neighbouring cells of a column in the bits of a
 * number and needs an addition to go down the column. Here a number holds one cell of all lanes instead, so a cell takes
 * five to eight simple steps, and nothing is lost if a query is shorter than a number. (Computing in this way is known as
 * bit slicing, or "bitwise parallel bulk computation" in the papers of Fujita, Nakano and Ito.)
 *
 * For that the text has to be turned around: for every column two vectors, with the low and the high bits of
 * its letter in each lane. That is done once for all queries. */
#ifndef PLANES_H
#define PLANES_H
#include <stdint.h>
#include "genome.h"
#include "query.h"

enum {
    PLANES_MOST_BYTES = 64, /* per vector */
    PLANES_GROUP = 8,       /* columns whose hits are put together */
    PLANES_ALIGN = 64,      /* of all memory for them */
};

/* Bytes per vector with this cpu_level(); a lane per bit. */
int planes_bytes(int level);
/* So many columns are turned around at once: `columns` must be a multiple of it. */
static inline int64_t planes_unit(int level) { return 4 * planes_bytes(level); }

/* The text of all lanes, whose letters begin at first + lane * apart (both multiples of 4; a lane may lie partly
 * or completely outside of the genome). `text` gets 2 vectors per column. */
void planes_turn(const Genome *g, int64_t first, int64_t apart, int64_t columns, void *text, int level);

/* Memory that planes_find needs, in bytes. */
int64_t planes_memory(const Query *q, int level);
/* Where the query ends with at most k errors in the columns [from, to), multiples of PLANES_GROUP; the hits of the first
 * m + k columns are not complete. hits: a vector for each group, a bit for each lane. Letters other than ACGT count as A. */
void planes_find(const Query *q, int64_t k, const void *text, int64_t from, int64_t to, void *hits, void *memory, int level);
#endif
