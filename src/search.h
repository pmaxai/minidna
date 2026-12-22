/* Finds every end position where a pattern matches with at most k errors. */
#ifndef SEARCH_H
#define SEARCH_H
#include <stdint.h>
typedef struct {
    int64_t start, end, cost;
} Hit;
typedef struct {
    Hit *hit;
    int64_t count, cap;
} Hits;
/* Appends the hits of pat[0..m) in text[0..n), by end. Codes as in genome.h;
 * all: every end position, else the best one of each run (SPEC.md). */
void search_text(const uint8_t *pat, int64_t m, const uint8_t *text, int64_t n, int64_t k, int all, Hits *out);
#endif
