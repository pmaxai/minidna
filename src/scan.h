/* The ways to find windows. The scan methods are FindFns (search.h). */
#ifndef SCAN_H
#define SCAN_H
#include "search.h"

void scan_seeds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
void scan_lanes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
/* Its time for one query, in nanoseconds on one thread. */
double scan_lanes_time(const Genome *g, const Query *q, int64_t k);

/* About how long scan_seeds will take, in nanoseconds on one thread. */
double scan_seeds_time(const Genome *g, const Query *q, int64_t n, int64_t k);

/* For few queries, on processors with AVX-512 VBMI (else their time is infinite). */
void scan_triples(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
double scan_triples_time(const Genome *g, const Query *q, int64_t n, int64_t k);
void scan_bytes(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
double scan_bytes_time(const Genome *g, const Query *q, int64_t n, int64_t k);
/* For few queries, on every processor. */
void scan_nibbles(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
double scan_nibbles_time(const Genome *g, const Query *q, int64_t n, int64_t k);

/* The expected time of the scan that will be used, in nanoseconds on one thread. */
typedef double (*TimeFn)(const Genome *g, const Query *q, int64_t n, int64_t k);

/* find_index.c: finds the windows of the queries for which the index is faster
 * than a scan; found[i] says for which. False if the index is damaged: then
 * nothing is found. */
bool find_with_index(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, TimeFn scan_time, Windows *windows,
                     bool *found);
#endif
