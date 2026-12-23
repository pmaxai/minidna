/* The scan methods: each one is a FindFn (search.h). */
#ifndef SCAN_H
#define SCAN_H
#include "search.h"

void scan_seeds(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows);
#endif
