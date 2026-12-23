/* Checks candidates: places where a seed stands. Those where the whole query
 * may match become survivors, which are later windows (search.h).
 *
 * Queries up to 64 letters, or 64 letters of longer ones, are compared here, 8
 * or 16 at a time; letters like N count as A, so a survivor may still turn out
 * to be none. verify.c does the rest.
 *
 * One Checker per thread; checkers_finish frees everything in them. */
#ifndef CHECK_H
#define CHECK_H
#include "search.h"
#include "seeds.h"

typedef struct {
    uint32_t query;
    Window w;
} Survivor;

typedef struct {
    Survivor *s;
    int64_t count, cap;
} Survivors;

/* A window that touches the last one is joined with it if it is of the same query. */
void survivors_add(Survivors *s, uint32_t query, int64_t lo, int64_t hi);
/* Moves the survivors of all threads into the windows of their queries and frees the lists. */
void survivors_collect(Survivors *s, int threads, Windows *windows);

typedef struct {
    const Seed *seed;
    int64_t pos;
} Candidate;

enum { CHECK_BUFFER = 256 };

typedef struct {
    const Genome *g;
    const Query *q;
    int64_t n, k;
    int level; /* cpu_level() */
    Survivors found;
    int32_t *last; /* per query: its newest survivor since checker_begin, or -1 */
    int64_t *spent; /* per query: letters compared since checker_begin */
    int64_t from, to; /* the piece of the genome being looked at */
    bool doubt;    /* the places come from an index: is the word really there? */
    bool wrong;    /* it was not */
    int waiting;
    Candidate wait[CHECK_BUFFER + 1]; /* one more for writing before looking */
} Checker;

void checker_init(Checker *c, const Genome *g, const Query *q, int64_t n, int64_t k);

/* Starts on the letters [from, to). A query with so many candidates there that
 * a plain scan would be faster gets the whole piece as a window. */
void checker_begin(Checker *c, int64_t from, int64_t to);
void checker_flush(Checker *c); /* at the end of the piece */

/* The word of the seed stands at pos. The seed must stay until the flush. */
static inline void checker_add(Checker *c, const Seed *seed, int64_t pos) {
    if (c->waiting == CHECK_BUFFER) checker_flush(c);
    int64_t at = pos - seed->at - c->k;
    const uint8_t *text = c->g->packed + (at > 0 ? at / 4 : 0);
    __builtin_prefetch(text);
    __builtin_prefetch(text + 15); /* what a query of 32 letters needs may go on in the next cache line */
    c->wait[c->waiting++] = (Candidate){seed, pos};
}

/* Whether each of these `lanes` rows may end within n letters behind its place;
 * a bit for each. 16 lanes for rows of up to 32 letters, 8 for up to 64. */
uint32_t rows_compare(const Rows *const *rows, const int64_t *at, int lanes, int64_t n, int64_t k, const uint8_t *packed, int level);

/* Like survivors_collect, and frees the checkers. */
void checkers_finish(Checker *c, int threads, Windows *windows);
#endif
