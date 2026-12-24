/* Printing hits, one line each, in the format of SPEC.md. */
#ifndef PRINT_H
#define PRINT_H
#include "align.h"
#include "search.h"

/* Set g and patterns (and align or colour) first; printer_free frees the rest. */
typedef struct {
    const Genome *g;
    const Patterns *patterns;
    int64_t exact_start, exact_end; /* as in SearchOptions */
    bool align;  /* the alignment as a seventh column */
    bool colour; /* a second line with the found letters, differences in colour */
    int64_t hits; /* printed so far */
    Cigar cigar;
    uint8_t *set, *code; /* the pattern as it lies on the minus strand, and the letters found */
    int64_t set_cap, code_cap;
} Printer;

void print_hits(void *printer, int64_t pattern, const Hit *h, int64_t n); /* a HitFn */
void printer_free(Printer *p);
#endif
