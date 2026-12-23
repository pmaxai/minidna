/* Seeds: short words of the genome that must appear near every hit.
 *
 * A query with at most k errors is cut into parts, and the errors are shared
 * out: if part i may have e_i errors and the (e_i + 1) add up to k + 1, then
 * in every hit at least one part i has no more than e_i errors (the pigeonhole
 * principle; Navarro & Raffinot 2002 call it "partitioning into exact and less
 * strict searching"). So near every hit the genome holds a word of `q` letters
 * that is the beginning of such a part with at most e_i errors. All these
 * words are listed; only where one of them stands can be a hit.
 *
 * Only words at positions divisible by `step` are looked at: then the words
 * have to be listed for each of the `step` offsets inside the part, but only
 * every step-th position of the genome has to be read (or indexed). */
#ifndef SEEDS_H
#define SEEDS_H
#include "query.h"
#include "sections.h"

enum { SEED_MOST_EXACT = 29 /* as many as genome_letters29 loads */, SEED_MAX_LETTERS = 16, SEED_MAX_ERRORS = 2, SEED_MAX_PARTS = 256, SEED_MAX_STEP = 64 };

/* 16 bytes, because there may be hundreds of thousands. */
typedef struct {
    uint32_t word;  /* q letters, 2 bits each, the first one lowest */
    int32_t at;     /* the word's place in the query, if there are no errors before it */
    uint16_t query; /* index; one search has at most 2048 queries (search.c) */
    uint8_t before, after; /* a hit starts at most `before` letters before position - at, and ends at
                              most `after` letters behind position - at + m; ALL_ERRORS stands for k */
    uint8_t letters;   /* in the word, 1 to 16 */
    uint8_t part;      /* number of the part */
    uint8_t left, len; /* len > 0: the letters [at - left, at - left + len) of the query must stand there exactly */
} Seed;
enum { ALL_ERRORS = 255 };

/* Queries longer than 64 letters are checked by comparing a section of 64. With
 * more than a third as many errors too much would be found by chance. */
enum { SECTION = 64, SECTION_MOST_ERRORS = 20 };

/* 64 letters of a longer query. */
typedef struct {
    Rows rows;
    int64_t from; /* its letter that they begin with */
} LongSection;

/* For part p of query i there is section[i * parts + p], if k <= SECTIONS_MOST_ERRORS, and for queries
 * longer than 64 letters whole[i * parts + p], if k <= SECTION_MOST_ERRORS; else these are NULL or empty.
 * The caller frees the arrays with seeds_free. */
typedef struct {
    Seed *s;
    int64_t count, cap;
    int64_t parts;
    Section *section;
    LongSection *whole;
    int64_t sections, section_cap, wholes, whole_cap; /* in these arrays */
} Seeds;

typedef struct {
    int32_t start, len, errors;
} Part;

/* How to cut one query. parts = 0: seeds don't help this query. */
typedef struct {
    int parts;
    double words;  /* how many words that makes, about */
    double chance; /* that one of them stands at a random position, about */
} Cut;

/* What the steps cost, in nanoseconds. */
typedef struct {
    double per_word;      /* listing it and putting it into the table */
    double per_candidate; /* checking a place where a word was found, for a query up to 64 letters */
    double positions;     /* how many positions are looked at */
} SeedCosts;

/* What words are wanted. `open`: words end where their part ends, so there
 * are shorter ones among them; else they are filled up with all possible
 * letters behind the part. */
typedef struct {
    int letters, step;
    bool open;
} Shape;

/* The time for checking a place, as a multiple of that for 23 letters and 3 errors. */
double seeds_check_time(const Query *q, int64_t k);

/* The best cut for words of this shape. *cost gets the expected time for this
 * query, without looking at the positions. Cuts that take `limit` or longer
 * are of no interest: if there is no better one, there are no parts and *cost
 * is infinite. */
Cut seeds_cut(const Query *q, int64_t k, Shape s, const SeedCosts *c, double limit, double *cost);
/* Whether two queries have the same cut. */
static inline bool seeds_alike(const Query *a, const Query *b) { return a->m == b->m && a->plain && b->plain; }

/* Appends the words of a query. The queries of one list come in rising order, all with the same k. */
void seeds_list(Seeds *out, const Query *q, uint32_t index, int64_t k, Cut cut, Shape s);
void seeds_free(Seeds *s);
#endif
