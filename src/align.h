/* The alignment of a pattern with the piece of the genome that it was found
 * in, as a CIGAR: = same, X changed, I only in the pattern, D only in the genome. */
#ifndef ALIGN_H
#define ALIGN_H
#include <stdint.h>

/* Text that grows; the caller frees `text` at the end and sets len = 0 to use it again. */
typedef struct {
    char *text;
    int64_t len, cap;
    char open; /* the operation that is still being counted */
    int64_t times;
} Cigar;

/* Appends the alignment of set[0..m) (see pattern.h) with code[0..n) (codes 0-4),
 * whose edit distance must be `cost`. The first `start` and the last `end` letters
 * of both are the same, and the errors lie between them. The text ends with a zero byte. */
void align(Cigar *out, const uint8_t *set, int64_t m, const uint8_t *code, int64_t n, int64_t cost, int64_t start, int64_t end);
#endif
