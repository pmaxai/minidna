/* The code of wave.c, included there once per width and kind of processor,
 * with LANES (blocks of 64 rows per vector), TARGET, LEVEL and NAME(x) defined. */
typedef uint64_t NAME(U) __attribute__((vector_size(8 * LANES)));

typedef struct {
    NAME(U) a, for_one, for_two, for_both; /* the masks for A, A^C, A^G, A^C^G^T */
    NAME(U) unused;                        /* rows that always match */
    NAME(U) code;                          /* the letter each lane is at */
    NAME(U) pv, mv;
    NAME(U) up, down; /* the last change of the last row of each block */
    NAME(U) low;      /* its value */
} NAME(Group);

TARGET static void NAME(set_masks)(NAME(Group) *g, const Query *q, int64_t groups) {
    int shift = (int)(-q->m & 63);
    for (int64_t w = 0; w < groups * LANES; w++) {
        NAME(Group) *x = &g[w / LANES];
        int i = (int)(w % LANES);
        uint64_t e[4] = {0};
        for (int c = 0; c < 4 && w < q->words; c++) {
            const uint64_t *eq = q->eq + c * q->words + w;
            e[c] = shift ? eq[0] << shift | (w ? eq[-1] >> (64 - shift) : 0) : eq[0];
        }
        x->a[i] = e[0];
        x->for_one[i] = e[0] ^ e[1];
        x->for_two[i] = e[0] ^ e[2];
        x->for_both[i] = e[0] ^ e[1] ^ e[2] ^ e[3];
        x->unused[i] = w ? 0 : (1ull << shift) - 1;
        x->code[i] = OTHER; /* the letters before the text match nothing: row i stays at i */
        x->low[i] = (uint64_t)((w + 1) * 64 - shift);
        x->up[i] = x->down[i] = x->mv[i] = 0;
        x->pv[i] = ~x->unused[i];
    }
}

/* Moves v on by one lane; lane 0 gets *first. Vectors go through pointers:
 * passing them by value depends on the processor. */
TARGET static inline __attribute__((always_inline)) void NAME(move_on)(NAME(U) *v, const uint64_t *first) {
#if LANES == 4 && LEVEL >= 2 /* gcc finds these steps for 8 lanes, but not for 4 */
    __m256i x = _mm256_permute4x64_epi64((__m256i)*v, 0x93);
    *v = (NAME(U))_mm256_blend_epi32(x, _mm256_set1_epi64x((int64_t)*first), 3);
#elif LANES == 4
    NAME(U) x = (NAME(U)){0} + *first;
    *v = __builtin_shufflevector(x, *v, 0, 4, 5, 6);
#else
    NAME(U) x = (NAME(U)){0} + *first;
    *v = __builtin_shufflevector(x, *v, 0, 8, 9, 10, 11, 12, 13, 14);
#endif
}

/* What the lanes give away in the steps of one round: [s + 1] in step s, [0]
 * what the round before left. */
typedef struct {
    NAME(U) up[CHECK + 1], down[CHECK + 1];
} NAME(Edge);

/* `steps` steps of one group. letter[s]: where its lane 0 goes in step s.
 * known: neither those nor the lanes' letters are others than ACGT. */
TARGET static inline __attribute__((always_inline)) void NAME(advance)(NAME(Group) *x, const uint64_t *letter, const NAME(Edge) *above, NAME(Edge) *edge, NAME(U) *lows, int64_t steps, bool known) {
    NAME(U) code = x->code, pv = x->pv, mv = x->mv, up = x->up, down = x->down, low = x->low;
    const NAME(U) a = x->a, for_one = x->for_one, for_two = x->for_two, for_both = x->for_both, unused = x->unused;
    edge->up[0] = up, edge->down[0] = down;
    for (int64_t s = 0; s < steps; s++) {
        NAME(move_on)(&code, &letter[s]);
        NAME(move_on)(&up, (const uint64_t *)&above->up[s] + LANES - 1);
        NAME(move_on)(&down, (const uint64_t *)&above->down[s] + LANES - 1);
        NAME(U) one = -(code & 1), two = -(code >> 1 & 1);
        NAME(U) e = a ^ (for_one & one) ^ (for_two & two) ^ (for_both & one & two);
        if (!known) e &= (code >> 2) - 1;
        e |= unused;
        NAME(U) xv = e | mv;
        e |= down;
        NAME(U) xh = (((e & pv) + pv) ^ pv) | e;
        NAME(U) ph = mv | ~(xh | pv), mh = pv & xh;
        NAME(U) next_up = ph >> 63, next_down = mh >> 63;
        low += next_up - next_down;
        ph = ph << 1 | up;
        mh = mh << 1 | down;
        pv = mh | ~(xv | ph);
        mv = ph & xv;
        up = next_up, down = next_down;
        edge->up[s + 1] = up, edge->down[s + 1] = down;
        lows[s] = low;
    }
    x->code = code, x->pv = pv, x->mv = mv, x->up = up, x->down = down, x->low = low;
}

/* NAME(Group) x begins at step t, below a group whose last row was above k until
 * now. Its first lane begins at the letter `at`, lane i at letter at - i. The
 * values before that only have to be large enough: they count up from the row
 * above, and by one more per lane, since that many letters lie between. */
TARGET static void NAME(begin)(NAME(Group) *x, const NAME(Group) *above, const uint8_t *text, int64_t n, int64_t at) {
    uint64_t value = above->low[LANES - 1] - above->up[LANES - 1] + above->down[LANES - 1];
    for (int i = 0; i < LANES; i++) {
        int64_t before = at - 1 - i;
        x->code[i] = code_at(text, n, before);
        x->pv[i] = ~0ull;
        x->mv[i] = x->up[i] = 0;
        x->down[i] = 1;
        x->low[i] = value + (uint64_t)(i + 64 * (i + 1));
    }
}

TARGET static inline __attribute__((always_inline)) void NAME(run)(NAME(Group) *g, int64_t groups, const Query *q, const uint8_t *text, int64_t n, int64_t k, int32_t *cost) {
    const int lane = (int)((q->words - 1) % LANES);
    int64_t last = 0, steps = n + q->words - 1;
    NAME(Edge) edges[2], top;
    NAME(U) lows[CHECK];
    memset(&top, 0, sizeof top); /* row 0 is always 0 */
    while (last < groups - 1 && (int64_t)g[last].low[LANES - 1] <= k + CHECK) last++;
    for (int64_t t = 0; t < steps; t += CHECK) {
        int64_t now = min64(CHECK, steps - t);
        for (int64_t i = 0; i <= last; i++) {
            const NAME(Edge) *above = i ? &edges[(i - 1) % 2] : &top;
            int64_t at = t - i * LANES;
            uint64_t letter[CHECK], all = 0;
            for (int s = 0; s < CHECK; s++) letter[s] = code_at(text, n, at + s), all |= letter[s];
            for (int s = 0; s < LANES; s++) all |= g[i].code[s];
            if (all < OTHER) NAME(advance)(&g[i], letter, above, &edges[i % 2], lows, now, true);
            else NAME(advance)(&g[i], letter, above, &edges[i % 2], lows, now, false);
        }
        for (int64_t s = 0; s < now; s++) {
            int64_t j = t + s - (q->words - 1);
            if (j >= 0) cost[j] = last == groups - 1 ? (int32_t)lows[s][lane] : INT32_MAX;
        }
        if (last < groups - 1 && (int64_t)g[last].low[LANES - 1] <= k + CHECK) {
            NAME(begin)(&g[last + 1], &g[last], text, n, t + now - LANES * (last + 1));
            last++;
        } else if (last > 0 && (int64_t)g[last - 1].low[LANES - 1] > k + CHECK) {
            int64_t least = INT64_MAX;
            for (int i = 0; i < LANES; i++) least = min64(least, (int64_t)g[last].low[i]);
            if (least >= k + 64) last--; /* no row of its blocks is at k or less */
        }
    }
}

TARGET static void NAME(costs)(const Query *q, const uint8_t *text, int64_t n, int64_t k, int32_t *cost) {
    NAME(Group) few[FEW], *g = few;
    int64_t groups = (q->words + LANES - 1) / LANES;
    char *memory = groups > FEW ? xmalloc((size_t)groups * sizeof *g + 63) : NULL;
    if (memory) g = (NAME(Group) *)(void *)(memory + (64 - (uintptr_t)memory % 64) % 64);
    NAME(set_masks)(g, q, groups);
    NAME(run)(g, groups, q, text, n, k, cost);
    xfree(memory);
}
