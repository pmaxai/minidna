/* The ways to find windows. The scan methods are FindFns (search.h). */
#ifndef SCAN_H
#define SCAN_H
#include "search.h"
#include "seeds.h"

void scan_seeds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
void scan_lanes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
/* Its time for one query with one hit, in nanoseconds on one thread. In a
 * short genome it makes everything a window if that is faster. */
double scan_lanes_time(const Genome *g, const Query *q, int64_t k);

/* For all queries of up to 16384 letters (others go to scan_lanes), whatever the number of errors. */
void scan_planes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
bool scan_planes_can(const Query *q);
/* The time for one query like that of scan_lanes, and how much of it is saved for the others of a group of PLANES_TOGETHER. */
double scan_planes_time(const Genome *g, const Query *q, int64_t k);
double scan_planes_turn_time(const Genome *g, const Query *q, int64_t k);
double scan_planes_least(void); /* it never takes less, so nothing more has to be calculated for a short genome */
enum { PLANES_TOGETHER = 64 };

/* scan_letters.c: scan_lanes or scan_planes for each query, whichever is faster; not for those that are left out (NULL: none are). */
void scan_letters(const Genome *g, const Query *q, int64_t n, const bool *leave_out, const SearchOptions *o, Windows *windows);
/* Its time for one query alone, and for n together. */
double scan_letters_time(const Genome *g, const Query *q, int64_t k);
double scan_letters_times(const Genome *g, const Query *q, int64_t n, int64_t k);

/* About how long scan_seeds will take, in nanoseconds on one thread; some
 * larger number if that is more than `limit`. *shape: the words for that. */
double scan_seeds_time(const Genome *g, const Query *q, int64_t n, int64_t k, double limit, Shape *shape);

/* For few queries, on processors with AVX-512 VBMI (else its time is infinite). */
void scan_triples(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
/* For few queries, on every processor. */
void scan_nibbles(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
/* About how long both take, like scan_seeds_time. */
void scan_few_times(const Genome *g, const Query *q, int64_t n, int64_t k, double limit, double *nibbles, double *triples);

/* For queries of up to 32 letters with not too many errors, best for many queries or with exact letters; others go to scan_seeds. */
void scan_bounds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
/* About how long it takes, like scan_seeds_time; infinite for other queries. */
double scan_bounds_time(const Genome *g, const Query *q, int64_t n, int64_t k);

/* The scan that will be used, and its expected time in nanoseconds on one thread. */
typedef struct {
    FindFn find; /* NULL: none has been chosen */
    double time;
    Shape shape; /* the words for scan_seeds */
} Chosen;
typedef Chosen (*ChooseFn)(const Genome *g, const Query *q, int64_t n, int64_t k);

/* find_index.c: finds the windows of the queries for which the index is faster
 * than a scan; found[i] says for which. False if the index is damaged: then
 * nothing is found. *scan gets the one chosen for all queries, if that was necessary. */
bool find_with_index(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, ChooseFn choose_scan, Windows *windows,
                     bool *found, Chosen *scan);
#endif
