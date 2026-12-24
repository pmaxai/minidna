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
    int64_t queries; /* the largest number of one, and 1 more */
} Survivors;

/* A window that touches the last one is joined with it if it is of the same query. */
void survivors_add(Survivors *s, uint32_t query, int64_t lo, int64_t hi);
/* Moves the survivors of all threads into the windows of their queries and frees the lists. */
void survivors_collect(Survivors *s, int threads, Windows *windows);

enum { RECENT = 1 << 13 };
enum { CHECK_BUFFER = 256, CHECK_ROOM = CHECK_BUFFER + 16 }; /* places that wait; more room, for writing before looking */

typedef struct {
    const Genome *g;
    const Query *q;
    int64_t n, k;
    int level; /* cpu_level() */
    const Seeds *seeds;
    Survivors found;
    int32_t *recent; /* the newest survivor for a query and a stretch of the genome, or -1; a table with RECENT entries */
    int64_t *spent; /* per query: letters compared since checker_begin */
    int64_t from, to; /* the piece of the genome being looked at */
    bool doubt;    /* the places come from an index: is the word really there? */
    bool wrong;    /* it was not */
    int waiting;
    SeedRef ref[CHECK_ROOM];   /* what may be there, */
    int64_t pos[CHECK_ROOM];   /* and where its word begins */
    uint32_t word[CHECK_ROOM]; /* only for `doubt` */
} Checker;

/* All candidates come from these seeds, which stay until checkers_finish. */
void checker_init(Checker *c, const Genome *g, const Query *q, int64_t n, int64_t k, const Seeds *seeds);

/* Starts on the letters [from, to). A query with so many candidates there that
 * a plain scan would be faster gets the whole piece as a window. */
void checker_begin(Checker *c, int64_t from, int64_t to);
void checker_flush(Checker *c); /* at the end of the piece */

/* The word of the seed stands at pos: but only if `really`, which costs no branch. */
static inline void checker_add_if(Checker *c, bool really, Seed seed, int64_t pos) {
    if (c->waiting == CHECK_BUFFER) checker_flush(c);
    c->ref[c->waiting] = seed.ref, c->pos[c->waiting] = pos, c->word[c->waiting] = seed.word;
    c->waiting += really;
    __builtin_prefetch(&c->seeds->section[seed.ref.part]);
}
static inline void checker_add(Checker *c, Seed seed, int64_t pos) { checker_add_if(c, true, seed, pos); }

/* Like survivors_collect, and frees the checkers. */
void checkers_finish(Checker *c, int threads, Windows *windows);
#endif
