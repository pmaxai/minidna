/* The inner loop of rows.c: one text to look for (Rows) and one place per lane, Myers'
 * algorithm in every lane. Included once per layout with WORD, LANES, VEC
 * (bytes per vector) and NAME(x) defined. Written with the vector types of gcc
 * and clang, which work on every processor. The lanes are in one vector of 64
 * bytes, or for AVX2 in two of 32 that take their steps in turns: gcc makes
 * slow code of the longer ones there, and one alone would mostly wait for the
 * step before. */
typedef WORD NAME(U) __attribute__((vector_size(VEC)));
typedef struct {
    NAME(U) a, for_one, for_two, for_both; /* the masks for A, A^C, A^G, A^C^G^T */
    NAME(U) pv, mv, text;
    NAME(U) cost, found; /* cost - k - 1: the top bit is set when it is a hit */
} NAME(Set);

ALWAYS_INLINE void NAME(step)(NAME(Set) *x, bool counted) {
    enum { TOP = 512 / LANES - 1 };
    NAME(U) pv = x->pv, mv = x->mv, one = -(x->text & 1), two = -(x->text >> 1 & 1);
    NAME(U) e = x->a ^ (x->for_one & one) ^ (x->for_two & two) ^ (x->for_both & one & two), xv = e | mv;
    NAME(U) xh = (((e & pv) + pv) ^ pv) | e;
    NAME(U) ph = mv | ~(xh | pv), mh = pv & xh;
    if (counted) {
        x->cost += (ph >> TOP) - (mh >> TOP);
        x->found |= x->cost;
    }
    ph += ph;
    x->pv = (mh + mh) | ~(xv | ph);
    x->mv = ph & xv;
    x->text >>= 2;
}

/* At any place the cost is the sum of the vertical steps: those up minus those down (Hyyro 2003). */
ALWAYS_INLINE void NAME(begin_counting)(NAME(Set) *x) {
    WORD up[VEC / sizeof(WORD)], down[VEC / sizeof(WORD)], cost[VEC / sizeof(WORD)];
    memcpy(up, &x->pv, VEC), memcpy(down, &x->mv, VEC), memcpy(cost, &x->cost, VEC);
    for (size_t i = 0; i < VEC / sizeof(WORD); i++) cost[i] += (WORD)__builtin_popcountll(up[i]) - (WORD)__builtin_popcountll(down[i]);
    memcpy(&x->cost, cost, VEC);
}

/* Bit i of the result: r[i] may end within n letters behind at[i]. With
 * `alike` all rows are the same, which saves collecting their masks. */
ALWAYS_INLINE uint32_t NAME(compare)(const Rows *const *r, const int64_t *at, const int64_t *errors, int64_t n, const uint8_t *packed, bool alike) {
    enum { BITS = 512 / LANES, PER_WORD = BITS / 2, SETS = 64 / VEC, EACH = LANES / SETS };
    const NAME(U) zero = {0};
    WORD in[5][LANES], limit[LANES];
    int64_t begin = INT64_MAX; /* so many letters can't reach the last row with few enough errors */
    for (int i = 0; i < (alike ? 1 : LANES); i++) {
        const uint64_t *h = r[i]->high;
        in[0][i] = (WORD)(h[0] >> (64 - BITS));
        in[1][i] = (WORD)((h[0] ^ h[1]) >> (64 - BITS));
        in[2][i] = (WORD)((h[0] ^ h[2]) >> (64 - BITS));
        in[3][i] = (WORD)((h[0] ^ h[1] ^ h[2] ^ h[3]) >> (64 - BITS));
        in[4][i] = (WORD)((WORD)~(WORD)0 << (BITS - r[i]->m));
    }
    for (int i = 0; i < LANES; i++) limit[i] = (WORD)(-errors[i] - 1), begin = min64(begin, r[i]->m - errors[i] - 1);
    NAME(Set) x[2]; /* only SETS of them are used */
    for (int set = 0; set < SETS; set++) {
        NAME(U) v[5];
        for (int i = 0; i < 5; i++) {
            if (alike) v[i] = zero + in[i][0];
            else memcpy(&v[i], in[i] + set * EACH, sizeof v[i]);
        }
        x[set] = (NAME(Set)){.a = v[0], .for_one = v[1], .for_two = v[2], .for_both = v[3], .pv = v[4]};
        memcpy(&x[set].cost, limit + set * EACH, sizeof x[set].cost);
    }
    NAME(Set) p = x[0], q = x[SETS - 1]; /* on their own, so that the compiler keeps them in registers */
#define BOTH(f, ...) f(&p, ##__VA_ARGS__), (void)(SETS > 1 ? f(&q, ##__VA_ARGS__) : (void)0)
    begin = max64(begin, 0);
    if (!begin) BOTH(NAME(begin_counting));
    for (int64_t j = 0; j < n;) {
        WORD letters[LANES];
        for (int i = 0; i < LANES; i++) letters[i] = (WORD)genome_letters32(packed, at[i] + j);
        memcpy(&p.text, letters, sizeof p.text);
        memcpy(&q.text, letters + (SETS - 1) * EACH, sizeof q.text);
        int64_t end = min64(j + PER_WORD, n);
        if (j < begin) {
            for (; j < min64(end, begin); j++) BOTH(NAME(step), false);
            if (j == begin) BOTH(NAME(begin_counting));
        }
        for (; j < end; j++) BOTH(NAME(step), true);
    }
#undef BOTH
    WORD found[LANES];
    memcpy(found, &p.found, sizeof p.found);
    if (SETS > 1) memcpy(found + (SETS - 1) * EACH, &q.found, sizeof q.found); /* else q took no steps */
    uint32_t may = 0;
    for (int i = 0; i < LANES; i++) may |= (uint32_t)(found[i] >> (BITS - 1)) << i;
    return may;
}
