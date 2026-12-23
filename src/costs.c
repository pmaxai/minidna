/* See costs.h. Myers' algorithm as in query.c, in blocks of 64 rows, one task
 * per lane, with the vector types of gcc and clang. The rows are moved up so
 * that the last one has the top bit; the unused ones below always match and so
 * stay 0. */
#include "costs.h"
#include "util.h"
#include <string.h>

typedef uint64_t U __attribute__((vector_size(64)));
typedef int32_t Costs __attribute__((vector_size(32)));
typedef uint8_t Codes[COSTS_LANES];

typedef struct {
    U a, for_one, for_two, for_both; /* the masks for A, A^C, A^G, A^C^G^T */
    U unused;                        /* rows that always match */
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

/* cost[j] for all lanes; returns the lanes with a cost <= k. */
static inline __attribute__((always_inline)) uint32_t run(const Block *b, int words, const uint64_t *start, const Codes *code, int64_t n, int64_t k, Costs *out) {
    U pv[COSTS_MOST_WORDS], mv[COSTS_MOST_WORDS], cost, found = {0};
    memcpy(&cost, start, sizeof cost);
    const U zero = {0}, over = zero + (uint64_t)k + 1;
    for (int w = 0; w < words; w++) pv[w] = ~b[w].unused, mv[w] = zero;
    for (int64_t j = 0; j < n; j++) {
        uint8_t v __attribute__((vector_size(8)));
        memcpy(&v, code[j], sizeof v);
        U c = __builtin_convertvector(v, U), one = -(c & 1), two = -(c >> 1 & 1), known = (c >> 2) - 1;
        U up = zero, down = zero; /* the change of the row above the block */
        for (int w = 0; w < words; w++) {
            U e = ((b[w].a ^ (b[w].for_one & one) ^ (b[w].for_two & two) ^ (b[w].for_both & one & two)) & known) | b[w].unused;
            U xv = e | mv[w];
            e |= down;
            U xh = (((e & pv[w]) + pv[w]) ^ pv[w]) | e;
            U ph = mv[w] | ~(xh | pv[w]), mh = pv[w] & xh;
            U up_next = ph >> 63, down_next = mh >> 63;
            ph = ph << 1 | up;
            mh = mh << 1 | down;
            pv[w] = mh | ~(xv | ph);
            mv[w] = ph & xv;
            up = up_next, down = down_next;
        }
        cost += up - down;
        found |= cost - over;
        out[j] = __builtin_convertvector(cost, Costs);
    }
    uint32_t any = 0;
    for (int i = 0; i < COSTS_LANES; i++) any |= (uint32_t)(found[i] >> 63) << i;
    return any;
}

/* One block per lane, which may match anywhere in the n letters from at[lane] on; the sum of the best costs. */
static inline __attribute__((always_inline)) int64_t best_costs(const Block *b, const uint8_t *packed, const int64_t *at, int64_t n) {
    const U zero = {0};
    U pv = ~zero, mv = zero, cost = zero + 64, best = cost;
    for (int64_t j = 0; j < n; j += 32) {
        uint64_t in[COSTS_LANES];
        U text;
        for (int i = 0; i < COSTS_LANES; i++) in[i] = genome_letters32(packed, at[i] + j);
        memcpy(&text, in, sizeof text);
        for (int64_t step = min64(n - j, 32); step > 0; step--, text >>= 2) {
            U one = -(text & 1), two = -(text >> 1 & 1);
            U e = b->a ^ (b->for_one & one) ^ (b->for_two & two) ^ (b->for_both & one & two), xv = e | mv;
            U xh = (((e & pv) + pv) ^ pv) | e;
            U ph = mv | ~(xh | pv), mh = pv & xh;
            cost += (ph >> 63) - (mh >> 63);
            U lower = (U)(cost < best);
            best = (cost & lower) | (best & ~lower);
            ph <<= 1;
            pv = mh << 1 | ~(xv | ph);
            mv = ph & xv;
        }
    }
    int64_t sum = 0;
    for (int i = 0; i < COSTS_LANES; i++) sum += (int64_t)best[i];
    return sum;
}

typedef int64_t (*BestFn)(const Block *b, const uint8_t *packed, const int64_t *at, int64_t n);
typedef uint32_t (*RunFn)(const Block *b, int words, const uint64_t *start, const Codes *code, int64_t n, int64_t k, Costs *out);
/* A known number of words lets the compiler keep everything in registers. */
#define RUN_FOR(NAME, TARGET)                                                                                                          \
    TARGET static uint32_t NAME(const Block *b, int words, const uint64_t *start, const Codes *code, int64_t n, int64_t k, Costs *out) { \
        if (words == 2) return run(b, 2, start, code, n, k, out);                                                                      \
        if (words == 3) return run(b, 3, start, code, n, k, out);                                                                      \
        return run(b, words, start, code, n, k, out);                                                                                  \
    }
#define BEST_FOR(NAME, TARGET) \
    TARGET static int64_t NAME(const Block *b, const uint8_t *packed, const int64_t *at, int64_t n) { \
        return best_costs(b, packed, at, n);                                                              \
    }
#if defined(__x86_64__)
BEST_FOR(best_avx2, __attribute__((target("avx2,bmi2"))))
BEST_FOR(best_avx512, __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2"))))
static BestFn choose_best(int level) { return level > 2 ? best_avx512 : level > 1 ? best_avx2 : NULL; }
RUN_FOR(run_avx2, __attribute__((target("avx2,bmi2"))))
RUN_FOR(run_avx512, __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2"))))
static RunFn choose_run(int level) { return level > 2 ? run_avx512 : run_avx2; }
bool costs_together(const Query *q, int64_t n, int level) {
    return level > 1 && q->words > 1 && q->words <= COSTS_MOST_WORDS && n <= COSTS_MOST_LETTERS;
}
#else
BEST_FOR(best_plain, )
static BestFn choose_best(int level) { return level > 1 ? best_plain : NULL; }
RUN_FOR(run_plain, )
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
