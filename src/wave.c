/* See wave.h. Myers' algorithm (JACM 1999) in blocks of 64 rows, as in
 * query.c. A block needs from the one above only the change of its last row at
 * the same letter. So if every block is one letter behind the one above, all
 * of them can be computed at the same time, and that change moves on by one
 * lane per step:
 *
 *     step t:  lane 0 is at letter t, lane 1 at t - 1, lane 2 at t - 2, ...
 *
 * The blocks of one vector are a group. Groups whose rows cannot hold a value up to k are
 * left out (Ukkonen 1985), which is looked at every CHECK steps. The rows are
 * moved down so that the last one is the last of its block; the unused ones
 * at the top of the first block always match and so stay 0. */
#include "wave.h"
#include "util.h"
#include <math.h>
#include <string.h>
#if defined(__x86_64__)
#include <immintrin.h>
#endif

enum { FEW = 4 /* groups that need no allocation */, CHECK = 8, OTHER = 4 /* the code of N */ };

static inline uint64_t code_at(const uint8_t *text, int64_t n, int64_t at) { return at >= 0 && at < n ? text[at] : OTHER; }

#define TARGET
#define LEVEL 0
#define LANES 4
#define NAME(x) x##_plain
#include "wave_template.h"
#undef TARGET
#undef LEVEL
#undef LANES
#undef NAME
#if defined(__x86_64__)
#define TARGET __attribute__((target("avx2,bmi2")))
#define LEVEL 2
#define LANES 4
#define NAME(x) x##_avx2
#include "wave_template.h"
#undef TARGET
#undef LEVEL
#undef LANES
#undef NAME
#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
#define LEVEL 3
#define LANES 4
#define NAME(x) x##_avx512
#include "wave_template.h"
#undef LANES
#undef NAME
#define LANES 8
#define NAME(x) x##_wide
#include "wave_template.h"
#endif

/* Nanoseconds with groups of `lanes` blocks. In a random text a row's value is
 * about half its number, so only the first rows matter, except in a hit, where
 * all are looked at in the end. */
static double time_with(const Query *q, int64_t n, int64_t k, int64_t lanes, double each) {
    int64_t groups = (q->words + lanes - 1) / lanes, needed = min64(groups, 1 + (11 * k / 5 + 44) / (64 * lanes));
    return each * ((double)(n + q->words) * (double)needed + (double)min64(n, q->m) * (double)(groups - needed) / 2);
}

static const double narrow_time[CPU_LEVELS] = {13, 13, 6.4, 5.5, 5.5}, wide_time = 6.8;

double wave_time(const Query *q, int64_t n, int64_t k, int level) {
    double narrow = time_with(q, n, k, 4, narrow_time[level]);
    return 300 + (level > 2 ? fmin(narrow, time_with(q, n, k, 8, wide_time)) : narrow);
}

bool wave_fits(const Query *q, int level) { return level > 1 && q->words > 1; }

void wave_costs(const Query *q, const uint8_t *text, int64_t n, int64_t k, int32_t *cost, int level) {
#if defined(__x86_64__)
    if (level > 2) (time_with(q, n, k, 8, wide_time) < time_with(q, n, k, 4, narrow_time[level]) ? costs_wide : costs_avx512)(q, text, n, k, cost);
    else if (level > 1) costs_avx2(q, text, n, k, cost);
    else costs_plain(q, text, n, k, cost);
#else
    (void)level;
    costs_plain(q, text, n, k, cost);
#endif
}
