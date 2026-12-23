/* Checks candidates: places where a seed stands. Those where the whole query
 * may match become survivors, which are later windows (search.h).
 *
 * Queries up to 64 letters are compared here, 8 or 16 at a time; letters like
 * N count as A, so a survivor may still turn out to be none. Longer queries
 * survive when an exact part is there completely; verify.c does the rest.
 *
 * One Checker per thread; checker_free frees everything in it. */
#ifndef CHECK_H
#define CHECK_H
#include "search.h"
#include "seeds.h"

typedef struct {
    uint32_t query;
    Window w;
} Survivor;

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
    Survivor *s;
    int64_t count, cap;
    int32_t *last; /* per query: its newest survivor since checker_begin, or -1 */
    int64_t *spent; /* per query: letters compared since checker_begin */
    int64_t from, to; /* the piece of the genome being looked at */
    int waiting;
    Candidate wait[CHECK_BUFFER];
} Checker;

void checker_init(Checker *c, const Genome *g, const Query *q, int64_t n, int64_t k);
void checker_free(Checker *c);

/* Starts on the letters [from, to). A query with so many candidates there that
 * a plain scan would be faster gets the whole piece as a window. */
void checker_begin(Checker *c, int64_t from, int64_t to);
void checker_flush(Checker *c); /* at the end of the piece */

/* The word of the seed stands at pos. The seed must stay until the flush. */
static inline void checker_add(Checker *c, const Seed *seed, int64_t pos) {
    if (c->waiting == CHECK_BUFFER) checker_flush(c);
    int64_t at = pos - seed->at - c->k;
    __builtin_prefetch(c->g->packed + (at > 0 ? at / 4 : 0));
    c->wait[c->waiting++] = (Candidate){seed, pos};
}

/* Moves the survivors of all threads into the windows of their queries. */
void checkers_collect(const Checker *c, int threads, Windows *windows);
#endif
