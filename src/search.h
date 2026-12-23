/* Searching: patterns in, hits out, in the order of SPEC.md "What a hit is".
 *
 * The work has two steps. A scan method finds *windows*: pieces of the genome
 * that together hold every hit completely (each with its whole match). Then
 * verify.c computes the exact costs inside the windows and picks the hits.
 * So a scan method can be wrong in one direction only: too many windows cost
 * time, a missing one loses hits. */
#ifndef SEARCH_H
#define SEARCH_H
#include "genome.h"
#include "query.h"

typedef struct {
    int64_t k;
    bool all;          /* every end position, else the best of each run */
    bool forward_only;
    int64_t exact_start, exact_end; /* so many first and last letters of every pattern must match exactly */
    bool no_starts;    /* leaves start at 0; faster, for counting */
    int threads;
    int64_t piece;     /* 0, or how many letters are worked on at once (for tests: many borders) */
    /* From the choice of the method to scan_seeds: the words it was chosen for
     * (seeds.h, Shape). Choosing again would take time, and could end differently. */
    struct {
        bool known;
        int letters, step, anchored;
    } words;
} SearchOptions;

/* Whether a pattern with so many letters has more letters that need not be exact than errors. */
static inline bool errors_fit(const SearchOptions *o, int64_t len) {
    return o->exact_start < len && o->exact_end < len - o->exact_start && o->k < len - o->exact_start - o->exact_end;
}

typedef struct {
    int64_t record, start, end, cost; /* positions within the record */
    int strand;                       /* 0: +, 1: - */
} Hit;

/* Called in order, with one or more hits of one pattern in one record. */
typedef void (*HitFn)(void *ctx, int64_t pattern, const Hit *hits, int64_t n);

/* k must be smaller than the number of every pattern's letters that need not be exact. False if the environment
 * names an unknown method (prints the reason). */
bool search(const Genome *g, const Patterns *ps, const SearchOptions *o, HitFn fn, void *ctx);

/* --- between the modules of the search ------------------------------------ */
typedef struct {
    int64_t lo, hi; /* letters from the start of the genome; may cross records */
} Window;

/* Windows of one query, sorted, neither overlapping nor touching. */
typedef struct {
    Window *w;
    int64_t count, cap;
} Windows;

/* A scan method fills windows[i] for query q[i] (they start empty). */
typedef void (*FindFn)(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);

/* verify.c: the hits of all queries; q holds the strands of a pattern next to
 * each other, + first. */
void verify(const Genome *g, const Query *q, int64_t n, const Windows *windows, const SearchOptions *o, HitFn fn,
            void *ctx);

/* Adds a window that starts at or behind the last one's start. */
void windows_add(Windows *ws, int64_t lo, int64_t hi);
#endif
