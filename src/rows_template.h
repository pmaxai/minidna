/* The inner loop of rows.c: one text to look for (Rows) and one place per lane, Myers'
 * algorithm in every lane. Included once per vector layout with WORD, SIGNED
 * (its signed type), LANES and NAME(x) defined. Written with the vector types
 * of gcc and clang, which work on every processor.
 *
 * Bit i of the result: r[i] may end within n letters behind at[i]. With
 * `alike` all rows are the same, which saves collecting their masks. */
ALWAYS_INLINE uint32_t NAME(compare)(const Rows *const *r, const int64_t *at, const int64_t *errors, int64_t n, const uint8_t *packed, bool alike) {
    typedef WORD U __attribute__((vector_size(64)));
    typedef SIGNED S __attribute__((vector_size(64)));
    enum { BITS = 512 / LANES, PER_WORD = BITS / 2 };
    const U zero = {0};
    WORD in[7][LANES];
    U v[7]; /* the masks for A, A^C, A^G, A^C^G^T; pv at the start; cost - k - 1: top bit set for a hit; text */
    for (int i = 0; i < (alike ? 1 : LANES); i++) {
        const uint64_t *h = r[i]->high;
        in[0][i] = (WORD)(h[0] >> (64 - BITS));
        in[1][i] = (WORD)((h[0] ^ h[1]) >> (64 - BITS));
        in[2][i] = (WORD)((h[0] ^ h[2]) >> (64 - BITS));
        in[3][i] = (WORD)((h[0] ^ h[1] ^ h[2] ^ h[3]) >> (64 - BITS));
        in[4][i] = (WORD)((WORD)~(WORD)0 << (BITS - r[i]->m));
    }
    for (int i = 0; i < LANES; i++) in[5][i] = (WORD)(r[i]->m - errors[i] - 1);
    for (int i = 0; i < 6; i++) {
        if (alike && i < 5) v[i] = zero + in[i][0];
        else memcpy(&v[i], in[i], sizeof v[i]);
    }
    U a = v[0], for_one = v[1], for_two = v[2], for_both = v[3], pv = v[4], cost = v[5], mv = zero, found = zero;
    for (int64_t j = 0; j < n; j += PER_WORD) {
        for (int i = 0; i < LANES; i++) in[6][i] = (WORD)genome_letters32(packed, at[i] + j);
        memcpy(&v[6], in[6], sizeof v[6]);
        U text = v[6];
        int64_t steps = n - j < PER_WORD ? n - j : PER_WORD;
        for (int64_t s = 0; s < steps; s++, text >>= 2) {
            U one = -(text & 1), two = -(text >> 1 & 1);
            U e = a ^ (for_one & one) ^ (for_two & two) ^ (for_both & one & two), xv = e | mv;
            U xh = (((e & pv) + pv) ^ pv) | e;
            U ph = mv | ~(xh | pv), mh = pv & xh;
            cost += (ph >> (BITS - 1)) - (mh >> (BITS - 1));
            found |= cost;
            ph <<= 1;
            pv = mh << 1 | ~(xv | ph);
            mv = ph & xv;
        }
    }
    S top = (S)found;
    uint32_t may = 0;
    memcpy(in[0], &top, sizeof top);
    for (int i = 0; i < LANES; i++) may |= (uint32_t)(in[0][i] >> (BITS - 1)) << i;
    return may;
}
