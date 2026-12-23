/* The inner loops of scan_myers.c, included there once per size of the numbers
 * and kind of processor, with WORD, SIGNED (its signed type), BITS (its size),
 * VEC (bytes per vector), TARGET, LEVEL and NAME(x) defined. One lane reads one
 * part of the genome; all lanes compare the same query. Written with the
 * vector types of gcc and clang, which work on every processor, but for a few
 * steps. A vector has to be one that the processor has: gcc makes slow code
 * for longer ones.
 *
 * Every step waits for the one before, so one vector would leave half of the
 * processor idle. Two vectors, called sets, are computed side by side.
 *
 * hit[b] gets a bit for each lane where the query may end in block b, that is
 * in the letters [at + b * BLOCK, at + (b + 1) * BLOCK). */
typedef WORD NAME(u) __attribute__((vector_size(VEC)));
typedef SIGNED NAME(s) __attribute__((vector_size(VEC)));
enum {
    NAME(EACH) = VEC * 8 / BITS, /* lanes per set */
    NAME(BLOCK) = BITS / 2,
    NAME(READ) = 128 / BITS, /* blocks read at once: 16 bytes per lane */
};

#if LEVEL >= 3
#define LOAD_PARTS(p, n)                                                                                                       \
    _mm512_inserti32x4(_mm512_inserti32x4(_mm512_inserti32x4(_mm512_castsi128_si512(LOAD16(p[0])), LOAD16(p[n]), 1), LOAD16(p[2 * n]), 2), \
                       LOAD16(p[3 * n]), 3)
#define INTERLEAVE(which, a, b) JOIN(_mm512_unpack##which##_epi, BITS)((__m512i)a, (__m512i)b)
#elif LEVEL == 2
#define LOAD_PARTS(p, n) _mm256_inserti128_si256(_mm256_castsi128_si256(LOAD16(p[0])), LOAD16(p[n]), 1)
#define INTERLEAVE(which, a, b) JOIN(_mm256_unpack##which##_epi, BITS)((__m256i)a, (__m256i)b)
#elif defined(__x86_64__)
#define LOAD_PARTS(p, n) LOAD16(p[0])
#define INTERLEAVE(which, a, b) JOIN(_mm_unpack##which##_epi, BITS)((__m128i)a, (__m128i)b)
#endif

/* The text of READ blocks from `from` on: text[b][set] holds the next letters
 * of each lane. Every lane begins at a multiple of BLOCK letters, so these are
 * whole words. */
TARGET static inline __attribute__((always_inline)) void NAME(read)(NAME(u) text[][SETS], const Lanes *l, int64_t from, int sets) {
    enum { N = NAME(READ), E = NAME(EACH) };
    const uint8_t *p[SETS * E];
    WORD other[SETS * E][N]; /* for lanes that are partly outside of the genome */
    for (int i = 0; i < sets * E; i++) {
        int64_t at = l->at[i] + from * NAME(BLOCK);
        p[i] = l->packed + at / 4;
        if (at >= 0 && at + N * NAME(BLOCK) <= l->letters) {
            if (from / N % 4 == 0) fetch_ahead(p[i], 64);
            continue;
        }
        /* there any letters do: they can only add hits that are none */
        for (int64_t b = 0; b < N; b++) other[i][b] = (WORD)genome_letters32(l->packed, min64(max64(at + b * NAME(BLOCK), 0), l->letters));
        p[i] = (const uint8_t *)other[i];
    }
#ifdef LOAD_PARTS
    for (int set = 0; set < sets; set++) {
        NAME(u) x[2][N];
        for (int i = 0; i < N; i++) x[0][i] = (NAME(u))LOAD_PARTS((p + set * E + i), N);
        /* interleaving the first half of the rows with the second, again and again, ends with rows and columns exchanged */
        int now = 0;
        for (int rows = N; rows > 1; rows /= 2, now ^= 1)
            for (int i = 0; i < N / 2; i++) {
                x[!now][2 * i] = (NAME(u))INTERLEAVE(lo, x[now][i], x[now][i + N / 2]);
                x[!now][2 * i + 1] = (NAME(u))INTERLEAVE(hi, x[now][i], x[now][i + N / 2]);
            }
        for (int b = 0; b < N; b++) text[b][set] = x[now][b];
    }
#else
    for (int i = 0; i < sets * E; i++)
        for (int b = 0; b < N; b++) {
            WORD x;
            memcpy(&x, p[i] + b * (int)sizeof x, sizeof x);
            text[b][i / E][i % E] = x;
        }
#endif
}
#undef LOAD_PARTS
#undef INTERLEAVE

/* The lanes of both sets with the top bit set, as bits. Vectors go through
 * pointers: passing them by value depends on the processor. */
TARGET static inline uint64_t NAME(mask)(const NAME(u) *v) {
#if LEVEL >= 3 && BITS == 16
    return _mm512_movepi16_mask((__m512i)v[0]) | (uint64_t)_mm512_movepi16_mask((__m512i)v[1]) << 32;
#elif LEVEL >= 3 && BITS == 32
    return _mm512_movepi32_mask((__m512i)v[0]) | (uint64_t)_mm512_movepi32_mask((__m512i)v[1]) << 16;
#elif LEVEL >= 3
    return _mm512_movepi64_mask((__m512i)v[0]) | (uint64_t)_mm512_movepi64_mask((__m512i)v[1]) << 8;
#elif LEVEL == 2 && BITS == 16 /* the pack puts the middle quarters in the wrong order */
    return (uint32_t)_mm256_movemask_epi8(_mm256_permute4x64_epi64(_mm256_packs_epi16((__m256i)v[0], (__m256i)v[1]), 0xd8));
#elif LEVEL == 2 && BITS == 32
    return (uint32_t)_mm256_movemask_ps((__m256)v[0]) | (uint32_t)_mm256_movemask_ps((__m256)v[1]) << 8;
#elif LEVEL == 2
    return (uint32_t)_mm256_movemask_pd((__m256d)v[0]) | (uint32_t)_mm256_movemask_pd((__m256d)v[1]) << 4;
#else
    uint64_t bits = 0;
    for (int i = 0; i < SETS * NAME(EACH); i++) bits |= (uint64_t)(v[i / NAME(EACH)][i % NAME(EACH)] >> (BITS - 1)) << i;
    return bits;
#endif
}

/* The masks for A, C, G, T, again and again in one vector; without shuffles
 * what `match` makes of them. */
typedef struct {
#if LEVEL >= 2
    NAME(u) letters;
#else
    NAME(u) a, for_one, for_two, for_both;
#endif
} NAME(Table);

TARGET static inline void NAME(table)(NAME(Table) *t, uint64_t a, uint64_t c, uint64_t g, uint64_t x) {
#if LEVEL >= 2
    for (int i = 0; i < NAME(EACH); i += 4) t->letters[i] = (WORD)a, t->letters[i + 1] = (WORD)c, t->letters[i + 2] = (WORD)g, t->letters[i + 3] = (WORD)x;
#else
    const NAME(u) zero = {0};
    t->a = zero + (WORD)a, t->for_one = zero + (WORD)(a ^ c), t->for_two = zero + (WORD)(a ^ g), t->for_both = zero + (WORD)(a ^ c ^ g ^ x);
#endif
}

/* Per lane, the mask for the letter in the lowest two bits of its text. */
TARGET static inline void NAME(match)(NAME(u) *e, const NAME(Table) *t, const NAME(u) *text) {
#if LEVEL >= 3
    *e = (NAME(u))JOIN(_mm512_permutexvar_epi, BITS)((__m512i)*text, (__m512i)t->letters);
#elif LEVEL == 2 && BITS == 32
    *e = (NAME(u))_mm256_permutevar8x32_epi32((__m256i)t->letters, (__m256i)*text);
#elif LEVEL == 2 && BITS == 16 /* the numbers of both bytes of a mask */
    __m256i at = _mm256_mullo_epi16(_mm256_and_si256((__m256i)*text, _mm256_set1_epi16(3)), _mm256_set1_epi16(0x0202));
    *e = (NAME(u))_mm256_shuffle_epi8((__m256i)t->letters, _mm256_add_epi16(at, _mm256_set1_epi16(0x0100)));
#elif LEVEL == 2 /* the numbers of both halves of a mask */
    __m256i at = _mm256_slli_epi64(_mm256_and_si256((__m256i)*text, _mm256_set1_epi64x(3)), 1);
    at = _mm256_add_epi64(_mm256_or_si256(at, _mm256_slli_epi64(at, 32)), _mm256_set1_epi64x(1ll << 32));
    *e = (NAME(u))_mm256_permutevar8x32_epi32((__m256i)t->letters, at);
#else
    const NAME(u) one = -(*text & 1), two = -(*text >> 1 & 1);
    *e = t->a ^ (t->for_one & one) ^ (t->for_two & two) ^ (t->for_both & one & two);
#endif
}

/* Queries that fit into one word: one set. */
typedef struct {
    NAME(u) pv, mv, cost, text, found; /* cost - k - 1: the top bit is set when it is a hit */
} NAME(Set);

TARGET static inline __attribute__((always_inline)) void NAME(step)(NAME(Set) *x, const NAME(Table) *table) {
    NAME(u) e, pv = x->pv, mv = x->mv;
    NAME(match)(&e, table, &x->text);
    NAME(u) xv = e | mv;
    NAME(u) xh = (((e & pv) + pv) ^ pv) | e;
    NAME(u) ph = mv | ~(xh | pv), mh = pv & xh;
    x->cost += (ph >> (BITS - 1)) - (mh >> (BITS - 1));
    x->found |= x->cost;
    ph += ph; /* a shift by 1, but a processor with AVX-512 can do two additions at a time and only one shift */
    x->pv = (mh + mh) | ~(xv | ph);
    x->mv = ph & xv;
    x->text >>= 2;
}

/* The rows are moved up so that the last one has the top bit. */
TARGET static void NAME(short)(const Query *q, const Lanes *l, int64_t k, uint64_t *hit) {
    const int move = 64 - BITS;
    const NAME(u) zero = {0};
    const uint64_t *high = q->rows.high;
    NAME(Table) table;
    NAME(table)(&table, high[0] >> move, high[1] >> move, high[2] >> move, high[3] >> move);
    NAME(Set) a = {.pv = zero + (WORD)((WORD)~(WORD)0 << (BITS - q->m)), .cost = zero + (WORD)(q->m - k - 1)}, b = a;
    NAME(u) ahead[NAME(READ)][SETS];
    for (int64_t block = 0; block < l->blocks; block++) {
        if (block % NAME(READ) == 0) NAME(read)(ahead, l, block, SETS);
        a.text = ahead[block % NAME(READ)][0], b.text = ahead[block % NAME(READ)][1];
        a.found = b.found = zero;
        for (int s = 0; s < NAME(BLOCK); s++) {
            NAME(step)(&a, &table);
            NAME(step)(&b, &table);
        }
        const NAME(u) found[SETS] = {a.found, b.found};
        hit[block] = NAME(mask)(found);
    }
}

#if BITS == 64 /* the only size for them */
/* How many bits are set in each number. */
TARGET static inline void NAME(count)(NAME(u) *x) {
    const NAME(u) zero = {0}, two = zero + 0x3333333333333333u, four = zero + 0x0f0f0f0f0f0f0f0fu;
    NAME(u) v = *x - (*x >> 1 & (zero + 0x5555555555555555u));
    v = (v & two) + (v >> 2 & two);
    v = (v + (v >> 4)) & four;
    v += v >> 8, v += v >> 16, v += v >> 32;
    *x = v & 127;
}

/* Longer queries, moved up like the short ones, so that every word ends with
 * its top bit; the unused rows in the first word always match. `state` has
 * room for 3 vectors per word and set. Words whose rows cannot hold a value up
 * to k in any lane are left out, as in query.c, but this is only looked at
 * every CHECK letters, so with that much to spare. */
TARGET static inline __attribute__((always_inline)) void NAME(some)(const Query *q, const Lanes *l, int64_t k, void *state, uint64_t *hit, const int sets) {
    enum { CHECK = 8 };
    const NAME(u) zero = {0};
    int64_t end = q->words - 1, last = min64(k / BITS, end), n = q->words;
    int unused = (int)(-q->m & (BITS - 1));
    NAME(u) (*pv)[SETS] = state, (*mv)[SETS] = pv + n;
    NAME(Table) *table = (NAME(Table) *)(void *)(mv + n);
    for (int64_t w = 0; w < n; w++) {
        uint64_t e[4];
        for (int c = 0; c < 4; c++) {
            const uint64_t *eq = q->eq + c * n + w;
            e[c] = !unused ? eq[0] : eq[0] << unused | (w ? eq[-1] >> (BITS - unused) : (1ull << unused) - 1);
        }
        NAME(table)(&table[w], e[0], e[1], e[2], e[3]);
    }
    NAME(u) low[SETS]; /* the value in the last row looked at, less k + 1: the top bit is set where it is at most k */
    for (int i = 0; i < sets; i++) {
        low[i] = zero + (WORD)((last + 1) * BITS - unused - k - 1);
        for (int64_t w = 0; w <= last; w++) pv[w][i] = ~zero, mv[w][i] = zero;
        pv[0][i] = ~zero << unused;
    }
    NAME(u) ahead[NAME(READ)][SETS];
    for (int64_t b = 0; b < l->blocks; b++) {
        if (b % NAME(READ) == 0) NAME(read)(ahead, l, b, sets);
        NAME(u) *text = ahead[b % NAME(READ)], found[SETS] = {zero, zero}; /* without a second set nothing is found in it */
        for (int s = 0; s < NAME(BLOCK); s++) {
            for (int i = 0; i < sets; i++) {
                NAME(u) up = zero, down = zero, letter = text[i];
                for (int64_t w = 0; w <= last; w++) {
                    NAME(u) e;
                    NAME(match)(&e, &table[w], &letter);
                    NAME(u) p = pv[w][i], m = mv[w][i], xv = e | m;
                    e |= down;
                    NAME(u) xh = (((e & p) + p) ^ p) | e;
                    NAME(u) ph = m | ~(xh | p), mh = p & xh;
                    NAME(u) next_up = ph >> (BITS - 1), next_down = mh >> (BITS - 1);
                    ph = (ph + ph) | up;
                    mh = (mh + mh) | down;
                    pv[w][i] = mh | ~(xv | ph);
                    mv[w][i] = ph & xv;
                    up = next_up, down = next_down;
                }
                low[i] += up - down;
                if (last == end) found[i] |= low[i];
                text[i] = letter >> 2;
            }
            if (s % CHECK != CHECK - 1) continue;
            NAME(u) near[SETS] = {zero, zero}, needed[SETS] = {zero, zero}; /* at most k + CHECK; less than one word more */
            for (int i = 0; i < sets; i++) near[i] = low[i] - CHECK, needed[i] = near[i] - BITS;
            if (last < end && NAME(mask)(near)) {
                last++;
                for (int i = 0; i < sets; i++) pv[last][i] = ~zero, mv[last][i] = zero, low[i] += BITS;
            } else if (last > 0 && !NAME(mask)(needed)) {
                /* the last row of the word above: go up all rows of this one */
                for (int i = 0; i < sets; i++) {
                    NAME(u) more = pv[last][i], less = mv[last][i];
                    NAME(count)(&more), NAME(count)(&less);
                    low[i] -= more - less;
                }
                last--;
            }
        }
        hit[b] = NAME(mask)(found);
    }
}

TARGET static void NAME(long)(const Query *q, const Lanes *l, int64_t k, void *state, uint64_t *hit) {
    if (l->sets == 1) NAME(some)(q, l, k, state, hit, 1);
    else NAME(some)(q, l, k, state, hit, SETS);
}
#endif
