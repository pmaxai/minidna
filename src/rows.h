/* Compares up to 64 letters with many places of the genome at once, with Myers'
 * bit-parallel algorithm in every lane of a vector. */
#ifndef ROWS_H
#define ROWS_H
#include "query.h"

/* Whether each of these `lanes` rows may end within n letters behind its place;
 * a bit for each. 16 lanes for rows of up to 32 letters, 8 for up to 64. */
uint32_t rows_compare(const Rows *const *rows, const int64_t *at, int lanes, int64_t n, int64_t k, const uint8_t *packed, int level);
#endif
