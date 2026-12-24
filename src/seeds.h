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
 * every step-th position of the genome has to be read (or indexed).
 *
 * Open words (Shape.open, for the index) may also begin before their part, with
 * any letters there. At an offset inside the part some of its letters are
 * missing in the word, and each of them makes 4 times as many places; a letter
 * before the part only makes 4 times as many words.
 *
 * If the queries have exact letters, the part with these can be anchored: its
 * words are only looked up where the exact letters stand, so it may have more
 * errors than the others, which then need fewer. And enough exact letters are
 * a cut of their own (Cut.exact_only). */
#ifndef SEEDS_H
#define SEEDS_H
#include "anchors.h"
#include "query.h"
#include "sections.h"

enum { SEED_MOST_EXACT = 29 /* as many as genome_letters29 loads */, SEED_MAX_LETTERS = 16, SEED_MAX_ERRORS = 3, SEED_MAX_PARTS = 256, SEED_MAX_STEP = 64, ANCHOR_MOST_LETTERS = 40 /* exact ones, and others in the part */ };

/* What a word belongs to. Small, because there may be millions: what is the same
 * for all words of a part is in PartInfo and Section. ranks.c and check.c also
 * take it apart as a number, the first field in the lowest bits. */
typedef struct {
    uint32_t part : 19;   /* number of the part, among those of all queries */
    uint32_t offset : 6;  /* the word begins so many letters behind PartInfo.start, if there are no errors before it */
    uint32_t letters : 5; /* in the word, 1 to 16 */
    uint32_t errors : 2;  /* that the part has at least where this word stands */
} SeedRef;
enum { SEEDS_MOST_PARTS = 1 << 19 };

typedef struct {
    uint32_t word; /* 2 bits per letter, the first one lowest */
    SeedRef ref;
} Seed;

typedef struct {
    int32_t start; /* first letter in the query, minus `ahead` */
    int32_t exact; /* letters of a part that must be there exactly, else 0 */
    uint8_t ahead; /* its words begin up to so many letters before it */
    uint8_t before, after; /* a hit starts at most `before` letters before the place where the query would without errors,
                              and ends at most `after` letters behind; ALL_ERRORS stands for k */
} PartInfo;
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
    Section *section; /* per part, `from` counted from the start of the part; says what query it is of */
    PartInfo *part;
    Block *block;     /* per part; only filled for queries longer than 64 letters, NULL if there are none */
    int64_t count, cap, parts, section_cap, part_cap, block_cap;
} Seeds;

typedef struct {
    int32_t start, len, errors;
    int32_t skip; /* its words begin so many letters behind its start (before it, if negative), or up to `step` - 1 more */
    bool plain;   /* only A, C, G, T */
    bool anchored; /* it holds the exact letters of the query's anchor (anchors.h), and its words stand right next to them */
} Part;

/* How to cut one query. parts = 0: seeds don't help this query. */
typedef struct {
    int parts;
    bool back;     /* parts with more errors than others are the last ones, not the first */
    bool exact_only; /* one part, the exact letters of the query's anchor: they have no errors, however many the others have */
    int anchor_letters, anchor_errors; /* with an anchored part: its letters without the exact ones, or 0 if there is none; its errors */
    double anchor_words; /* about how many words that one has */
    double words;  /* how many words the other parts make, about */
    double chance; /* that one of them stands at a random position, about */
    double check;  /* the time for checking a place where one of them stands, on average */
} Cut;

/* What the steps cost, in nanoseconds. */
typedef struct {
    double per_word;      /* listing it and putting it into the table */
    double per_place;     /* finding out which word stands at a place, and a look at the letters next to it */
    double per_compare;   /* comparing 23 letters there */
    double positions;     /* how many positions are looked at */
    double anchors[2];    /* how many anchors there are of queries that have them on the left, on the right */
    bool rough;           /* a quick estimate is enough, to choose between shapes */
} SeedCosts;

/* What words are wanted. `open`: words end where their part ends, so there
 * are shorter ones among them; else they are filled up with all possible
 * letters behind the part. */
typedef struct {
    int letters, step;
    bool open;
    double place; /* only for `open`: a place for a word of full length costs as much as listing so many words, times the places it has by chance */
    int anchored; /* letters of the words next to anchors; 0: no parts are anchored. `letters` may be 0, too: then all are */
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

/* Appends the words of a query and what belongs to them. The words next to anchors go to anchored[0] if these are
 * on the left, else to anchored[1], of which only the words are used; NULL if the shape has none. */
void seeds_list(Seeds *out, Seeds *anchored, const Query *q, uint32_t index, int64_t k, Cut cut, Shape s);
void seeds_free(Seeds *s);
#endif
