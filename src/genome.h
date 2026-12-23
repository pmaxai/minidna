/* A genome in memory: all records one after another, packed with 2 bits per
 * letter (A C G T = 0 1 2 3; letter i in bits 2*(i%4) of byte i/4). Every
 * other letter is stored as A and listed in `run`. It comes from a FASTA file
 * or is mapped straight from a .mdna file.
 *
 * A Genome owns everything it points to; genome_close frees it. */
#ifndef GENOME_H
#define GENOME_H
#include <stdbool.h>
#include <stdint.h>
#include <string.h>
#include "index.h"
#include "util.h"

/* Readable bytes behind the last packed one, so that reading 8 bytes (or one
 * vector) at any letter is always allowed. */
#define PACKED_PAD 128

typedef struct {
    char *name; /* NULL: it has none */
    int64_t start, len; /* in letters, from the start of the genome */
} Record;

typedef struct {
    int64_t start, len;
    uint8_t letter; /* upper case */
} Run;

typedef struct Genome {
    const uint8_t *packed;
    int64_t letters;
    Record *rec;
    int64_t records;
    Run *run; /* sorted, not overlapping */
    int64_t runs;
    void *owner;  /* what to free for `packed`: its memory, the mapped file, or NULL if it is someone else's */
    Mapping *map; /* the mapped file, if `packed` is part of it */
    Index index;
} Genome;

/* Opens a FASTA or .mdna file, recognised by its content. On failure prints
 * the reason and returns false; *g is then empty. */
bool genome_open(Genome *g, const char *path);
void genome_close(Genome *g);

/* Tells the system how a mapped file will be read next: here and there (it
 * then doesn't read ahead), or from the beginning to the end. */
void genome_expect(const Genome *g, bool scattered);

/* The record that holds a letter; empty records are never returned. */
int64_t genome_record_at(const Genome *g, int64_t pos);
/* Letters [pos, pos+n) as codes 0-3, 4 for anything else. */
void genome_codes(const Genome *g, int64_t pos, int64_t n, uint8_t *code);
/* Letters [pos, pos+n) as text. */
void genome_text(const Genome *g, int64_t pos, int64_t n, char *text);

/* 32 letters from pos on, 2 bits each; pos may lie up to 256 letters behind the end. */
static inline uint64_t genome_letters32(const uint8_t *packed, int64_t pos) {
    uint64_t a;
    memcpy(&a, packed + pos / 4, 8);
    int r = (int)(pos % 4) * 2;
    return r ? a >> r | (uint64_t)packed[pos / 4 + 8] << (64 - r) : a;
}

/* At least 29 letters from pos on, the first one lowest. Without a branch: where
 * the positions follow no pattern, one of four guesses above goes wrong. */
static inline uint64_t genome_letters29(const uint8_t *packed, int64_t pos) {
    uint64_t a;
    memcpy(&a, packed + (uint64_t)pos / 4, 8);
    return a >> (uint64_t)pos % 4 * 2;
}

/* The first `letters` of 16 letters with the first one in the highest bits. */
static inline uint32_t genome_word_first_high(uint32_t w, int letters) {
    w = (w >> 2 & 0x33333333u) | (w & 0x33333333u) << 2;
    w = (w >> 4 & 0x0f0f0f0fu) | (w & 0x0f0f0f0fu) << 4;
    return __builtin_bswap32(w) >> (32 - 2 * letters);
}

/* fasta.c: reads FASTA from memory. */
bool fasta_parse(Genome *g, const char *data, int64_t size, const char *path);
/* Plain letters, one record without a name per text; sizes may be NULL if the texts end with a zero. */
bool texts_parse(Genome *g, const char *const *texts, const size_t *sizes, int64_t count);

/* Packs n plain letters, all others as A; false if there are spaces or line ends
 * among them, which must be left out. Writes up to n / 4 + 8 bytes. */
bool letters_pack(const char *text, int64_t n, uint8_t *packed, int level);
/* The same one by one, codes 0-4. */
void letters_codes(const char *text, int64_t n, uint8_t *code);

/* mdna.c: the packed file. */
bool mdna_is(const void *data, int64_t size);
/* The genome then points into `data`, which must begin at a multiple of 8. */
bool mdna_open(Genome *g, const void *data, int64_t size, const char *path);
bool mdna_write(const Genome *g, const char *path);

/* A whole file in memory: mapped if possible, else read. */
typedef struct {
    void *data;
    int64_t size;
    Mapping *map; /* else data is allocated */
} FileData;
bool file_load(FileData *f, const char *path);
void file_free(FileData *f);
#endif
