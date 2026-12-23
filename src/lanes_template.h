/* The inner loops of scan_myers.c, included there once per vector layout with
 * WORD, SIGNED (its signed type), LANES and NAME(x) defined. One lane reads
 * one part of the genome; all lanes compare the same query. Written with the
 * vector types of gcc and clang, which work on every processor.
 *
 * hit[b] gets a bit for each lane where the query may end in block b, that is
 * in the letters [at + b * BLOCK, at + (b + 1) * BLOCK). */
typedef WORD NAME(u) __attribute__((vector_size(64)));
typedef SIGNED NAME(s) __attribute__((vector_size(64)));
enum { NAME(BITS) = 512 / LANES, NAME(BLOCK) = NAME(BITS) / 2 };

/* Vectors go through pointers: passing them by value depends on the processor. */
ALWAYS_INLINE void NAME(read)(NAME(u) *v, const Lanes *l, int64_t skip) {
    WORD text[LANES];
    /* outside of the genome any letters do: they can only add hits that are none */
    for (int i = 0; i < LANES; i++) text[i] = (WORD)genome_letters32(l->packed, min64(max64(l->at[i] + skip, 0), l->letters));
    memcpy(v, text, sizeof *v);
}

/* Which lanes are not zero, as bits. */
ALWAYS_INLINE uint32_t NAME(mask)(const NAME(s) *v) {
    SIGNED x[LANES];
    uint32_t bits = 0;
    memcpy(x, v, sizeof x);
    for (int i = 0; i < LANES; i++) bits |= (uint32_t)(x[i] != 0) << i;
    return bits;
}

/* Queries that fit into one word. The rows are moved up so that the last one has the top bit. */
ALWAYS_INLINE void NAME(short)(const Query *q, const Lanes *l, int64_t k, uint32_t *hit) {
    const int bits = NAME(BITS), move = 64 - bits;
    const NAME(u) zero = {0};
    WORD a = (WORD)(q->rows.high[0] >> move), c = (WORD)(q->rows.high[1] >> move), g = (WORD)(q->rows.high[2] >> move), t = (WORD)(q->rows.high[3] >> move);
    const NAME(u) base = zero + a, for_one = zero + (WORD)(a ^ c), for_two = zero + (WORD)(a ^ g), for_both = zero + (WORD)(a ^ c ^ g ^ t);
    NAME(u) pv = zero + (WORD)((WORD)~(WORD)0 << (bits - q->m)), mv = zero;
    /* cost - k - 1: the top bit is set when it is a hit */
    NAME(u) cost = zero + (WORD)(q->m - k - 1);
    for (int64_t b = 0; b < l->blocks; b++) {
        NAME(u) text, found = zero;
        NAME(read)(&text, l, b * NAME(BLOCK));
        for (int s = 0; s < NAME(BLOCK); s++, text >>= 2) {
            NAME(u) one = -(text & 1), two = -(text >> 1 & 1);
            NAME(u) e = base ^ (for_one & one) ^ (for_two & two) ^ (for_both & one & two), xv = e | mv;
            NAME(u) xh = (((e & pv) + pv) ^ pv) | e;
            NAME(u) ph = mv | ~(xh | pv), mh = pv & xh;
            cost += (ph >> (bits - 1)) - (mh >> (bits - 1));
            found |= cost;
            ph <<= 1;
            pv = mh << 1 | ~(xv | ph);
            mv = ph & xv;
        }
        NAME(s) yes = (NAME(s))(found >> (bits - 1));
        hit[b] = NAME(mask)(&yes);
    }
}

/* Longer queries: `state` has room for 2 vectors per word. Words whose rows
 * cannot hold a value up to k in any lane are left out, as in query.c, but
 * this is only looked at every CHECK letters, so with that much to spare. */
ALWAYS_INLINE void NAME(long)(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit) {
    enum { CHECK = 8 };
    const int bits = NAME(BITS);
    const NAME(u) zero = {0};
    int64_t end = q->words - 1, last = min64(k / bits, end), n = q->words;
    int top = (int)((q->m - 1) % bits);
    NAME(u) *pv = state, *mv = pv + n;
    NAME(s) low = (NAME(s))(zero + (WORD)(last == end ? q->m : (last + 1) * bits)); /* the value in the last row looked at */
    for (int64_t w = 0; w <= last; w++) pv[w] = ~zero, mv[w] = zero;
    for (int64_t b = 0; b < l->blocks; b++) {
        NAME(u) text;
        NAME(read)(&text, l, b * NAME(BLOCK));
        NAME(s) found = {0};
        for (int s = 0; s < NAME(BLOCK); s++, text >>= 2) {
            NAME(u) one = -(text & 1), two = -(text >> 1 & 1), both = one & two, up = zero, down = zero;
            for (int64_t w = 0; w <= last; w++) {
                WORD a = (WORD)q->eq[w], c = (WORD)q->eq[n + w], g = (WORD)q->eq[2 * n + w], t = (WORD)q->eq[3 * n + w];
                NAME(u) e = (zero + a) ^ ((zero + (WORD)(a ^ c)) & one) ^ ((zero + (WORD)(a ^ g)) & two) ^
                            ((zero + (WORD)(a ^ c ^ g ^ t)) & both);
                NAME(u) p = pv[w], m = mv[w], xv = e | m;
                e |= down;
                NAME(u) xh = (((e & p) + p) ^ p) | e;
                NAME(u) ph = m | ~(xh | p), mh = p & xh;
                if (w == last) {
                    int row = w == end ? top : bits - 1;
                    low += (NAME(s))((ph >> row & 1) - (mh >> row & 1));
                }
                NAME(u) next_up = ph >> (bits - 1), next_down = mh >> (bits - 1);
                ph = ph << 1 | up;
                mh = mh << 1 | down;
                pv[w] = mh | ~(xv | ph);
                mv[w] = ph & xv;
                up = next_up, down = next_down;
            }
            if (last == end) found |= (NAME(s))(low <= (SIGNED)k);
            if (s % CHECK != CHECK - 1) continue;
            NAME(s) near = (NAME(s))(low <= (SIGNED)(k + 1 + CHECK)), needed = (NAME(s))(low < (SIGNED)(k + 1 + CHECK + bits));
            if (last < end && NAME(mask)(&near)) {
                last++;
                pv[last] = ~zero, mv[last] = zero;
                low += (SIGNED)(last == end ? q->m - end * bits : bits);
            } else if (last > 0 && !NAME(mask)(&needed)) {
                /* the last row of the word above: go up all rows of this one */
                for (int r = last == end ? top : bits - 1; r >= 0; r--) low -= (NAME(s))((pv[last] >> r & 1) - (mv[last] >> r & 1));
                last--;
            }
        }
        hit[b] = NAME(mask)(&found);
    }
}
