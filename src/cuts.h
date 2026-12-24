/* Cutting a query into parts for the seeds (seeds.h explains the idea), and
 * the cost model that finds the best cut for words of a given shape. */
#ifndef CUTS_H
#define CUTS_H
#include "anchors.h"
#include "query.h"

enum { SEED_MOST_EXACT = 29 /* as many as genome_letters29 loads */, SEED_MAX_LETTERS = 16, SEED_MAX_ERRORS = 3, SEED_MAX_PARTS = 256, SEED_MAX_STEP = 64, ANCHOR_MOST_LETTERS = 40 /* exact ones, and others in the part */ };
enum { SECTION = 64 }; /* the most letters of a block */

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

/* The parts of a cut (cut->parts of them), in order. */
void cut_parts(const Query *q, int64_t k, const Cut *cut, Shape s, Part *p);
/* The parts that belong together with each one; see seeds.h. */
typedef struct {
    Part pair[SEED_MAX_PARTS], block[SEED_MAX_PARTS];
} Groups;
void cut_groups(const Query *q, int64_t k, const Cut *cut, const Part *p, Groups *g);
/* How much a letter of the query says: 1, or less if it stands for several, nothing for N. */
double letter_weight(const Query *q, int64_t i);
/* The letters of the query's anchor. */
static inline int64_t anchor_letters(const Query *q) { return q->anchor.right ? q->exact_end : q->exact_start; }
#endif
