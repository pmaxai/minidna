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
 * The same goes for groups of parts: in every hit there is a group in which the
 * errors of the group (all its (e_i + 1) minus 1) are not exceeded, and in it a
 * part with no more than its own. So a place where a word stands is only
 * interesting if its whole group fits (after Myers 1994, "A sublinear algorithm
 * for approximate keyword searching"). Here two or three neighbouring parts
 * are a pair, and pairs of together up to 64 letters a block. And a word tells
 * how many errors its part has at least: the rest of the pair may only have
 * what is left of the limit. Most words have as many errors as they may.
 *
 * Only words at positions divisible by `step` are looked at: then the words
 * have to be listed for each of the `step` offsets inside the part, but only
 * every step-th position of the genome has to be read (or indexed). */
#ifndef SEEDS_H
#define SEEDS_H
#include "query.h"
#include "sections.h"

enum { SEED_MOST_EXACT = 29 /* as many as genome_letters29 loads */, SEED_MAX_LETTERS = 16, SEED_MAX_ERRORS = 3, SEED_MAX_PARTS = 256, SEED_MAX_STEP = 64 };

/* 16 bytes, because there may be hundreds of thousands. */
typedef struct {
    union {
        uint32_t word; /* q letters, 2 bits each, the first one lowest */
        uint32_t next; /* in ranks.h, where the place of a seed tells its word: another seed for it, or 0 */
    };
    int32_t at;     /* the word's place in the query, if there are no errors before it */
    uint32_t part : 25;   /* number of the part, among those of all queries */
    uint32_t errors : 2;  /* that the part has at least where this word stands */
    uint32_t letters : 5; /* in the word, 1 to 16 */
    uint8_t before, after; /* a hit starts at most `before` letters before position - at, and ends at
                              most `after` letters behind position - at + m; ALL_ERRORS stands for k */
    uint8_t left, len; /* len > 0: the letters [at - left, at - left + len) of the query must stand there exactly */
} Seed;
enum { ALL_ERRORS = 255, SECTION = 64 };

/* Up to 64 letters of a query longer than that: the block of a part, or as much
 * of it as fits, next to the part. */
typedef struct {
    Rows rows;
    int32_t from, errors; /* begins at this letter of the query; how many may be in there */
} Block;

/* The caller frees the arrays with seeds_free. */
typedef struct {
    Seed *s;
    Section *section; /* per part; says what query it is of */
    Block *block;     /* per part; only filled for queries longer than 64 letters, NULL if there are none */
    int64_t count, cap, parts, section_cap, block_cap;
} Seeds;

typedef struct {
    int32_t start, len, errors;
    int32_t skip; /* its words begin so many letters behind its start, or up to `step` - 1 more */
    bool plain;   /* only A, C, G, T */
} Part;

/* How to cut one query. parts = 0: seeds don't help this query. */
typedef struct {
    int parts;
    bool back;     /* parts with more errors than others are the last ones, not the first */
    double words;  /* how many words that makes, about */
    double chance; /* that one of them stands at a random position, about */
    double check;  /* the time for checking a place where one of them stands, on average */
} Cut;

/* What the steps cost, in nanoseconds. */
typedef struct {
    double per_word;      /* listing it and putting it into the table */
    double per_place;     /* finding out which word stands at a place, and a look at the letters next to it */
    double per_compare;   /* comparing 23 letters there */
    double positions;     /* how many positions are looked at */
    bool rough;           /* a quick estimate is enough, to choose between shapes */
} SeedCosts;

/* What words are wanted. `open`: words end where their part ends, so there
 * are shorter ones among them; else they are filled up with all possible
 * letters behind the part. */
typedef struct {
    int letters, step;
    bool open;
} Shape;

/* The best cut for words of this shape. *cost gets the expected time for this
 * query, without looking at the positions. Cuts that take `limit` or longer
 * are of no interest: if there is no better one, there are no parts and *cost
 * is infinite. */
Cut seeds_cut(const Query *q, int64_t k, Shape s, const SeedCosts *c, double limit, double *cost);
/* Whether two queries have the same cut (should the hashes of different ones be equal, it costs only time). */
static inline bool seeds_alike(const Query *a, const Query *b) { return a->m == b->m && a->plain == b->plain && a->choices == b->choices; }

/* The last two cuts for one shape: with letters like N the strands differ, and they take turns. {0} at first. */
typedef struct {
    const Query *q[2];
    Cut cut[2];
    double cost[2];
    int next;
} Cuts;
/* The same as seeds_cut, but does nothing if a query like this one was among the last two. */
Cut seeds_cut_again(Cuts *last, const Query *q, int64_t k, Shape s, const SeedCosts *c, double limit, double *cost);

/* Appends the words of a query and what belongs to them. */
void seeds_list(Seeds *out, const Query *q, uint32_t index, int64_t k, Cut cut, Shape s);
void seeds_free(Seeds *s);
#endif
