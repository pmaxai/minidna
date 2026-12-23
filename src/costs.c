/* See costs.h. Myers' algorithm as in query.c, in blocks of 64 rows, one task
 * per lane, with the vector types of gcc and clang. The rows are moved up so
 * that the last one has the top bit; the unused ones below always match and so
 * stay 0. */
#include "costs.h"
#include "util.h"
#include <string.h>

typedef uint64_t Lanes[COSTS_LANES];
typedef int32_t Costs[COSTS_LANES];
typedef uint8_t Codes[COSTS_LANES];

typedef struct {
    Lanes a, for_one, for_two, for_both; /* the masks for A, A^C, A^G, A^C^G^T */
    Lanes unused;                        /* rows that always match */
} Block;

static void set_lane(Block *b, int lane, const Query *q) {
    int shift = (int)(-q->m & 63);
    for (int64_t w = 0; w < q->words; w++) {
        uint64_t e[4];
        for (int c = 0; c < 4; c++) {
            const uint64_t *eq = q->eq + c * q->words + w;
            e[c] = shift ? eq[0] << shift | (w ? eq[-1] >> (64 - shift) : 0) : eq[0];
        }
        b[w].a[lane] = e[0];
        b[w].for_one[lane] = e[0] ^ e[1];
        b[w].for_two[lane] = e[0] ^ e[2];
        b[w].for_both[lane] = e[0] ^ e[1] ^ e[2] ^ e[3];
        b[w].unused[lane] = w ? 0 : (1ull << shift) - 1;
    }
}

typedef uint32_t (*RunFn)(const Block *b, int words, const uint64_t *start, const Codes *code, int64_t n, int64_t k, Costs *out);
typedef int64_t (*BestFn)(const Block *b, const uint8_t *packed, const int64_t *at, int64_t n);
#if defined(__x86_64__)
#include <immintrin.h>
#define TARGET __attribute__((target("avx2,bmi2")))
#define LANES 4
#define NAME(x) x##_avx2
#include "costs_template.h"
#undef TARGET
#undef LANES
#undef NAME
#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
#define LANES 8
#define NAME(x) x##_avx512
#include "costs_template.h"
static BestFn choose_best(int level) { return level > 2 ? best_avx512 : level > 1 ? best_avx2 : NULL; }
static RunFn choose_run(int level) { return level > 2 ? run_avx512 : run_avx2; }
bool costs_together(const Query *q, int64_t n, int level) {
    return level > 1 && q->words > 1 && q->words <= COSTS_MOST_WORDS && n <= COSTS_MOST_LETTERS;
}
#else
#define TARGET
#define LANES 2
#define NAME(x) x##_plain
#include "costs_template.h"
static BestFn choose_best(int level) { return level > 1 ? best_plain : NULL; }
static RunFn choose_run(int level) { return (void)level, run_plain; }
bool costs_together(const Query *q, int64_t n, int level) { return (void)q, (void)n, (void)level, false; }
#endif

void costs_find(CostTask *t, int tasks, int64_t k, int level) {
    Block b[COSTS_MOST_WORDS];
    uint64_t start[COSTS_LANES];
    Codes code[COSTS_MOST_LETTERS];
    Costs out[COSTS_MOST_LETTERS];
    int64_t n = 0;
    for (int i = 0; i < tasks; i++) n = max64(n, t[i].n);
    for (int i = 0; i < COSTS_LANES; i++) {
        const CostTask *x = &t[i < tasks ? i : 0];
        set_lane(b, i, x->q);
        start[i] = (uint64_t)x->q->m;
        for (int64_t j = 0; j < x->n; j++) code[j][i] = x->text[j];
        for (int64_t j = x->n; j < n; j++) code[j][i] = 4; /* matches nothing, so the cost never gets lower there */
    }
    uint32_t any = choose_run(level)(b, (int)t->q->words, start, code, n, k, out);
    for (int i = 0; i < tasks; i++) {
        t[i].any = any >> i & 1;
        for (int64_t j = 0; t[i].any && j < t[i].n; j++) t[i].cost[j] = out[j][i];
    }
}

bool costs_hopeless(const Query *q, const Genome *g, int64_t from, int64_t n, int64_t k, int level) {
    BestFn best = choose_best(level);
    /* A section can be shifted by the errors before it, or by those behind it. */
    int64_t room = 64 + n - q->m + 2 * k, sections = q->m / 64, sum = 0;
    if (n < q->m - k) return true;
    if (!best || q->words <= COSTS_MOST_WORDS || room > q->m || room > g->letters) return false;
    int64_t batches = (sections + COSTS_LANES - 1) / COSTS_LANES;
    for (int64_t batch = 0; batch < batches && sum <= k; batch++) {
        Block b;
        int64_t at[COSTS_LANES];
        for (int i = 0; i < COSTS_LANES; i++) {
            int64_t w = batch + i * batches; /* far from each other: a wrong place often has one good part */
            bool none = w >= sections;       /* then the lane matches everywhere and costs nothing */
            const uint64_t *eq = q->eq + (none ? 0 : w);
            uint64_t e[4] = {eq[0], eq[q->words], eq[2 * q->words], eq[3 * q->words]};
            b.a[i] = none ? ~0ull : e[0];
            b.for_one[i] = none ? 0 : e[0] ^ e[1];
            b.for_two[i] = none ? 0 : e[0] ^ e[2];
            b.for_both[i] = none ? 0 : e[0] ^ e[1] ^ e[2] ^ e[3];
            /* more letters than those of the window, or an N taken for an A, can only make the sum smaller */
            at[i] = none ? 0 : min64(max64(from + w * 64 - k, 0), g->letters - room);
        }
        sum += best(&b, g->packed, at, room);
    }
    return sum > k;
}
