/* The inner loops of scan_myers.c, included there once per vector layout and
 * kind of processor, with WORD, SIGNED (its signed type), LANES, TARGET, LEVEL
 * and NAME(x) defined. One lane reads one part of the genome; all lanes
 * compare the same query. Written with the vector types of gcc and clang,
 * which work on every processor, but for the one step in `match`.
 *
 * hit[b] gets a bit for each lane where the query may end in block b, that is
 * in the letters [at + b * BLOCK, at + (b + 1) * BLOCK). */
typedef WORD NAME(u) __attribute__((vector_size(64)));
typedef SIGNED NAME(s) __attribute__((vector_size(64)));
enum { NAME(BITS) = 512 / LANES, NAME(BLOCK) = NAME(BITS) / 2 };

/* The text of the blocks [from, from + n): text[b] holds the next letters of
 * each lane. Every lane begins at a multiple of BLOCK letters, so these are
 * whole words. */
TARGET static inline void NAME(read)(WORD text[][LANES], const Lanes *l, int64_t from, int64_t n) {
#if LEVEL >= 3 && LANES == 32 /* so little at a time that loading takes long: 4 blocks at once */
    int64_t begin = l->at[0] + from * NAME(BLOCK), end = l->at[LANES - 1] + (from + n) * NAME(BLOCK);
    if (begin >= 0 && end <= l->letters && n % 4 == 0) {
        for (int64_t b = 0; b < n; b += 4) {
            uint64_t in[LANES];
            for (int i = 0; i < LANES; i++) {
                const uint8_t *p = l->packed + (l->at[i] + (from + b) * NAME(BLOCK)) / 4;
                memcpy(&in[i], p, sizeof in[i]);
                if (b % READ_BLOCKS == 0) fetch_ahead(p, 64);
            }
            __m512i out[4];
            columns_avx512(in, out);
            for (int j = 0; j < 4; j++) _mm512_storeu_si512(text[b + j], out[j]);
        }
        return;
    }
#endif
    for (int i = 0; i < LANES; i++) {
        int64_t at = l->at[i] + from * NAME(BLOCK);
        if (at >= 0 && at + n * NAME(BLOCK) <= l->letters) {
            const uint8_t *p = l->packed + at / 4;
            for (int64_t b = 0; b < n; b++) memcpy(&text[b][i], p + b * (int64_t)sizeof(WORD), sizeof(WORD));
            fetch_ahead(p, n * (int64_t)sizeof(WORD));
            continue;
        }
        /* outside of the genome any letters do: they can only add hits that are none */
        for (int64_t b = 0; b < n; b++)
            text[b][i] = (WORD)genome_letters32(l->packed, min64(max64(at + b * NAME(BLOCK), 0), l->letters));
    }
}

/* The lanes with the top bit set, as bits. Vectors go through pointers:
 * passing them by value depends on the processor. */
TARGET static inline uint32_t NAME(mask)(const NAME(u) *v) {
#if LEVEL >= 3 && LANES == 32
    return _mm512_movepi16_mask((__m512i)*v);
#elif LEVEL >= 3 && LANES == 16
    return _mm512_movepi32_mask((__m512i)*v);
#elif LEVEL >= 3
    return _mm512_movepi64_mask((__m512i)*v);
#elif LEVEL == 2 && LANES == 32
    const __m256i *x = (const __m256i *)(const void *)v; /* the pack puts the middle quarters in the wrong order */
    __m256i bytes = _mm256_packs_epi16(_mm256_loadu_si256(x), _mm256_loadu_si256(x + 1));
    return (uint32_t)_mm256_movemask_epi8(_mm256_permute4x64_epi64(bytes, 0xd8));
#elif LEVEL == 2 && LANES == 16
    const float *x = (const float *)(const void *)v;
    return (uint32_t)_mm256_movemask_ps(_mm256_loadu_ps(x)) | (uint32_t)_mm256_movemask_ps(_mm256_loadu_ps(x + 8)) << 8;
#elif LEVEL == 2
    const double *x = (const double *)(const void *)v;
    return (uint32_t)_mm256_movemask_pd(_mm256_loadu_pd(x)) | (uint32_t)_mm256_movemask_pd(_mm256_loadu_pd(x + 4)) << 4;
#else
    WORD x[LANES];
    uint32_t bits = 0;
    memcpy(x, v, sizeof x);
    for (int i = 0; i < LANES; i++) bits |= (uint32_t)(x[i] >> (NAME(BITS) - 1)) << i;
    return bits;
#endif
}

/* The masks for A, C, G, T, again and again in one vector. */
TARGET static inline void NAME(table)(NAME(u) *v, uint64_t a, uint64_t c, uint64_t g, uint64_t t) {
    WORD x[LANES];
    for (int i = 0; i < LANES; i += 4) x[i] = (WORD)a, x[i + 1] = (WORD)c, x[i + 2] = (WORD)g, x[i + 3] = (WORD)t;
    memcpy(v, x, sizeof x);
}

/* Per lane, the mask for the letter in the lowest two bits of its text. */
TARGET static inline void NAME(match)(NAME(u) *e, const NAME(u) *table, const NAME(u) *text) {
#if LEVEL >= 3 && LANES == 32
    *e = (NAME(u))_mm512_permutexvar_epi16((__m512i)*text, (__m512i)*table);
#elif LEVEL >= 3 && LANES == 16
    *e = (NAME(u))_mm512_permutexvar_epi32((__m512i)*text, (__m512i)*table);
#elif LEVEL >= 3
    *e = (NAME(u))_mm512_permutexvar_epi64((__m512i)*text, (__m512i)*table);
#elif LEVEL == 2
    __m256i masks = _mm256_loadu_si256((const __m256i *)(const void *)table);
    for (int half = 0; half < 2; half++) {
        __m256i at = _mm256_loadu_si256((const __m256i *)(const void *)text + half);
#if LANES == 32 /* the numbers of both bytes of a mask */
        at = _mm256_add_epi16(_mm256_mullo_epi16(_mm256_and_si256(at, _mm256_set1_epi16(3)), _mm256_set1_epi16(0x0202)), _mm256_set1_epi16(0x0100));
        _mm256_storeu_si256((__m256i *)(void *)e + half, _mm256_shuffle_epi8(masks, at));
        continue;
#elif LANES == 8 /* the numbers of both halves of a mask */
        at = _mm256_slli_epi64(_mm256_and_si256(at, _mm256_set1_epi64x(3)), 1);
        at = _mm256_add_epi64(_mm256_or_si256(at, _mm256_slli_epi64(at, 32)), _mm256_set1_epi64x(1ll << 32));
#endif
        _mm256_storeu_si256((__m256i *)(void *)e + half, _mm256_permutevar8x32_epi32(masks, at));
    }
#else
    const NAME(u) zero = {0}, one = -(*text & 1), two = -(*text >> 1 & 1);
    WORD a = (*table)[0], c = (*table)[1], g = (*table)[2], t = (*table)[3];
    *e = (zero + a) ^ ((zero + (WORD)(a ^ c)) & one) ^ ((zero + (WORD)(a ^ g)) & two) ^ ((zero + (WORD)(a ^ c ^ g ^ t)) & one & two);
#endif
}

/* Queries that fit into one word. The rows are moved up so that the last one has the top bit. */
TARGET static void NAME(short)(const Query *q, const Lanes *l, int64_t k, uint32_t *hit) {
    const int bits = NAME(BITS), move = 64 - bits;
    const NAME(u) zero = {0};
    const uint64_t *high = q->rows.high;
    NAME(u) table;
    NAME(table)(&table, high[0] >> move, high[1] >> move, high[2] >> move, high[3] >> move);
    NAME(u) pv = zero + (WORD)((WORD)~(WORD)0 << (bits - q->m)), mv = zero;
    /* cost - k - 1: the top bit is set when it is a hit */
    NAME(u) cost = zero + (WORD)(q->m - k - 1);
    WORD ahead[READ_BLOCKS][LANES];
    for (int64_t b = 0; b < l->blocks; b++) {
        NAME(u) text, found = zero;
        if (b % READ_BLOCKS == 0) NAME(read)(ahead, l, b, min64(READ_BLOCKS, l->blocks - b));
        memcpy(&text, ahead[b % READ_BLOCKS], sizeof text);
        for (int s = 0; s < NAME(BLOCK); s++, text >>= 2) {
            NAME(u) e;
            NAME(match)(&e, &table, &text);
            NAME(u) xv = e | mv;
            NAME(u) xh = (((e & pv) + pv) ^ pv) | e;
            NAME(u) ph = mv | ~(xh | pv), mh = pv & xh;
            cost += (ph >> (bits - 1)) - (mh >> (bits - 1));
            found |= cost;
            ph <<= 1;
            pv = mh << 1 | ~(xv | ph);
            mv = ph & xv;
        }
        hit[b] = NAME(mask)(&found);
    }
}

#if LANES == 8 /* the only layout for them */
/* Longer queries: `state` has room for 3 vectors per word. Words whose rows
 * cannot hold a value up to k in any lane are left out, as in query.c, but
 * this is only looked at every CHECK letters, so with that much to spare. */
TARGET static void NAME(long)(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit) {
    enum { CHECK = 8 };
    const int bits = NAME(BITS);
    const NAME(u) zero = {0};
    int64_t end = q->words - 1, last = min64(k / bits, end), n = q->words;
    int top = (int)((q->m - 1) % bits);
    NAME(u) *pv = state, *mv = pv + n, *table = mv + n;
    for (int64_t w = 0; w < n; w++) NAME(table)(&table[w], q->eq[w], q->eq[n + w], q->eq[2 * n + w], q->eq[3 * n + w]);
    NAME(s) low = (NAME(s))(zero + (WORD)(last == end ? q->m : (last + 1) * bits)); /* the value in the last row looked at */
    for (int64_t w = 0; w <= last; w++) pv[w] = ~zero, mv[w] = zero;
    WORD ahead[READ_BLOCKS][LANES];
    for (int64_t b = 0; b < l->blocks; b++) {
        NAME(u) text, found = zero;
        if (b % READ_BLOCKS == 0) NAME(read)(ahead, l, b, min64(READ_BLOCKS, l->blocks - b));
        memcpy(&text, ahead[b % READ_BLOCKS], sizeof text);
        for (int s = 0; s < NAME(BLOCK); s++, text >>= 2) {
            NAME(u) up = zero, down = zero;
            for (int64_t w = 0; w <= last; w++) {
                NAME(u) e;
                NAME(match)(&e, &table[w], &text);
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
            if (last == end) found |= (NAME(u))(low <= (SIGNED)k);
            if (s % CHECK != CHECK - 1) continue;
            NAME(u) near = (NAME(u))(low <= (SIGNED)(k + 1 + CHECK)), needed = (NAME(u))(low < (SIGNED)(k + 1 + CHECK + bits));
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
#endif
