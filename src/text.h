/* Searching for one pattern in short texts that come one at a time, without
 * allocating anything: a text with no hit is done after one quick look. */
#ifndef TEXT_H
#define TEXT_H
#include "query.h"
#include "search.h"

enum { TEXT_MOST = 2048, TEXT_MOST_LOOKS = 64 }; /* letters; sections of both strands */

/* A piece of a query that is looked for first. Every hit has one of its query's
 * sections with at most `errors` errors. */
typedef struct {
    Rows rows;
    int strand;
    int64_t errors, behind; /* letters of the query behind the section */
} Look;

typedef struct {
    Query q[2]; /* + and, unless forward_only, - */
    int strands;
    int64_t k;
    bool all;
    int level; /* cpu_level() */
    bool fits; /* else every text is TEXT_UNFIT */
    Look look[TEXT_MOST_LOOKS]; /* set by text_prepare */
    int looks; /* 0: nothing can be ruled out quickly */
} TextSearch;

/* After everything above `fits` is set. */
void text_prepare(TextSearch *t);

/* Called for each hit, in order; false stops the search. */
typedef bool (*TextHitFn)(void *ctx, const Hit *hit);

/* TEXT_UNFIT: this text or pattern is too long or needs cleaning; use search(). */
typedef enum { TEXT_DONE, TEXT_STOPPED, TEXT_UNFIT } TextResult;
TextResult text_search(const TextSearch *t, const char *text, int64_t n, TextHitFn fn, void *ctx);
#endif
