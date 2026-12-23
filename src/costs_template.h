/* The inner loops of costs.c, included there once per kind of processor, with
 * LANES (numbers of 64 bits per vector: as many as the processor has, because
 * gcc makes slow code for longer vectors), TARGET and NAME(x) defined. They
 * work on the LANES lanes of COSTS_LANES from `lane` on. */
typedef uint64_t NAME(U) __attribute__((vector_size(8 * LANES)));

TARGET static inline __attribute__((always_inline)) NAME(U) NAME(load)(const uint64_t *lanes) {
    NAME(U) x;
    memcpy(&x, lanes, sizeof x);
    return x;
}

/* Bytes to numbers of 64 bits; gcc does it one by one for __builtin_convertvector. */
TARGET static inline __attribute__((always_inline)) NAME(U) NAME(widen)(const uint8_t *code) {
#if LANES == 8
    return (NAME(U))_mm512_cvtepu8_epi64(_mm_loadl_epi64((const __m128i *)(const void *)code));
#elif LANES == 4
    int32_t four;
    memcpy(&four, code, sizeof four);
    return (NAME(U))_mm256_cvtepu8_epi64(_mm_cvtsi32_si128(four));
#else
    NAME(U) x;
    for (int i = 0; i < LANES; i++) x[i] = code[i];
    return x;
#endif
}

/* cost[j] for these lanes; returns those with a cost <= k. */
TARGET static inline __attribute__((always_inline)) uint32_t NAME(some)(const Block *b, int words, const uint64_t *start, const Codes *code, int64_t n, int64_t k, Costs *out, int lane) {
    typedef NAME(U) U;
    typedef int32_t Half __attribute__((vector_size(4 * LANES)));
    const U zero = {0}, over = zero + (uint64_t)k + 1;
    U pv[COSTS_MOST_WORDS], mv[COSTS_MOST_WORDS], cost = NAME(load)(start + lane), found = zero;
    for (int w = 0; w < words; w++) pv[w] = ~NAME(load)(b[w].unused + lane), mv[w] = zero;
    for (int64_t j = 0; j < n; j++) {
        U c = NAME(widen)(code[j] + lane), one = -(c & 1), two = -(c >> 1 & 1), known = (c >> 2) - 1;
        U up = zero, down = zero; /* the change of the row above the block */
        for (int w = 0; w < words; w++) {
            U e = NAME(load)(b[w].a + lane) ^ (NAME(load)(b[w].for_one + lane) & one) ^ (NAME(load)(b[w].for_two + lane) & two) ^
                  (NAME(load)(b[w].for_both + lane) & one & two);
            e &= known;
            if (!w) e |= NAME(load)(b[w].unused + lane);
            U xv = e | mv[w];
            e |= down;
            U xh = (((e & pv[w]) + pv[w]) ^ pv[w]) | e;
            U ph = mv[w] | ~(xh | pv[w]), mh = pv[w] & xh;
            U up_next = ph >> 63, down_next = mh >> 63;
            ph = (ph + ph) | up; /* additions, because shifts are rarer in processors */
            mh = (mh + mh) | down;
            pv[w] = mh | ~(xv | ph);
            mv[w] = ph & xv;
            up = up_next, down = down_next;
        }
        cost += up - down;
        found |= cost - over;
        Half costs = __builtin_convertvector(cost, Half);
        memcpy(out[j] + lane, &costs, sizeof costs);
    }
    uint32_t any = 0;
    for (int i = 0; i < LANES; i++) any |= (uint32_t)(found[i] >> 63) << i;
    return any << lane;
}

/* One block per lane, which may match anywhere in the n letters from at[lane] on; the sum of the best costs. */
TARGET static inline __attribute__((always_inline)) int64_t NAME(best_of)(const Block *b, const uint8_t *packed, const int64_t *at, int64_t n, int lane) {
    typedef NAME(U) U;
    const U zero = {0}, a = NAME(load)(b->a + lane), for_one = NAME(load)(b->for_one + lane);
    const U for_two = NAME(load)(b->for_two + lane), for_both = NAME(load)(b->for_both + lane);
    U pv = ~zero, mv = zero, cost = zero + 64, best = cost;
    for (int64_t j = 0; j < n; j += 32) {
        uint64_t in[LANES];
        for (int i = 0; i < LANES; i++) in[i] = genome_letters32(packed, at[lane + i] + j);
        U text = NAME(load)(in);
        for (int64_t step = min64(n - j, 32); step > 0; step--, text >>= 2) {
            U one = -(text & 1), two = -(text >> 1 & 1);
            U e = a ^ (for_one & one) ^ (for_two & two) ^ (for_both & one & two), xv = e | mv;
            U xh = (((e & pv) + pv) ^ pv) | e;
            U ph = mv | ~(xh | pv), mh = pv & xh;
            cost += (ph >> 63) - (mh >> 63);
            U lower = (U)(cost < best);
            best = (cost & lower) | (best & ~lower);
            ph += ph;
            pv = (mh + mh) | ~(xv | ph);
            mv = ph & xv;
        }
    }
    int64_t sum = 0;
    for (int i = 0; i < LANES; i++) sum += (int64_t)best[i];
    return sum;
}

TARGET static uint32_t NAME(run)(const Block *b, int words, const uint64_t *start, const Codes *code, int64_t n, int64_t k, Costs *out) {
    uint32_t any = 0;
    for (int lane = 0; lane < COSTS_LANES; lane += LANES) {
        /* a known number of words lets the compiler keep everything in registers */
        if (words == 2) any |= NAME(some)(b, 2, start, code, n, k, out, lane);
        else if (words == 3) any |= NAME(some)(b, 3, start, code, n, k, out, lane);
        else any |= NAME(some)(b, words, start, code, n, k, out, lane);
    }
    return any;
}

TARGET static int64_t NAME(best)(const Block *b, const uint8_t *packed, const int64_t *at, int64_t n) {
    int64_t sum = 0;
    for (int lane = 0; lane < COSTS_LANES; lane += LANES) sum += NAME(best_of)(b, packed, at, n, lane);
    return sum;
}
