/* Sequences read from FASTA. A Genome owns its records; genome_free frees them. */
#ifndef GENOME_H
#define GENOME_H
#include <stdbool.h>
#include <stdint.h>
typedef struct {
    char *id;
    uint8_t *code; /* per letter: 0-3 for A C G T, 4 for anything else */
    char *text;    /* the letters, upper case, U as T; only kept for patterns */
    int64_t len;
} Record;
typedef struct {
    Record *rec;
    int64_t count;
} Genome;
/* On failure prints the reason to stderr and returns false. */
bool genome_load(Genome *g, const char *path, bool keep_text);
bool genome_add(Genome *g, const char *id, const char *letters); /* keeps text */
void genome_free(Genome *g);
#endif
