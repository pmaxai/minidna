/* The inner loops of planes.c, included there once per kind of processor, with VEC (bytes per vector), LEVEL, TARGET and
 * NAME(x) defined. */
typedef uint64_t NAME(U) __attribute__((vector_size(VEC)));
#define U NAME(U)

/* a | b | c, a | (b & ~c), (a | b) & ~c, a & c | b & ~c */
#if LEVEL >= 3
#define THREE(a, b, c, how) (U)_mm512_ternarylogic_epi64((__m512i)(a), (__m512i)(b), (__m512i)(c), how)
#define ANY3(a, b, c) THREE(a, b, c, 0xfe)
#define OR_BUT(a, b, c) THREE(a, b, c, 0xf4)
#define ANY_BUT(a, b, c) THREE(a, b, c, 0x54)
#define PICK(a, b, c) THREE(a, b, c, 0xe4)
#define BOTH(a, a_not, b, b_not) THREE(a, a_not, (b) ^ (b_not), 0x28)
#define LOW(a, b) (U)_mm512_unpacklo_epi8((__m512i)(a), (__m512i)(b))
#define HIGH(a, b) (U)_mm512_unpackhi_epi8((__m512i)(a), (__m512i)(b))
#else
#define ANY3(a, b, c) ((a) | (b) | (c))
#define OR_BUT(a, b, c) ((a) | ((b) & ~(c)))
#define ANY_BUT(a, b, c) (((a) | (b)) & ~(c))
#define BOTH(a, a_not, b, b_not) (((a) ^ (a_not)) & ((b) ^ (b_not)))
#define PICK(a, b, c) (((a) & (c)) | ((b) & ~(c)))
#if LEVEL == 2
#define LOW(a, b) (U)_mm256_unpacklo_epi8((__m256i)(a), (__m256i)(b))
#define HIGH(a, b) (U)_mm256_unpackhi_epi8((__m256i)(a), (__m256i)(b))
#elif defined(__x86_64__)
#define LOW(a, b) (U)_mm_unpacklo_epi8((__m128i)(a), (__m128i)(b))
#define HIGH(a, b) (U)_mm_unpackhi_epi8((__m128i)(a), (__m128i)(b))
#else
#define LOW(a, b) NAME(shuffle)(a, b, 0)
#define HIGH(a, b) NAME(shuffle)(a, b, 8)
static inline U NAME(shuffle)(U a, U b, int from) {
    uint8_t x[16], y[16], z[16];
    memcpy(x, &a, 16), memcpy(y, &b, 16);
    for (int i = 0; i < 8; i++) z[2 * i] = x[from + i], z[2 * i + 1] = y[from + i];
    memcpy(&a, z, 16);
    return a;
}
#endif
#endif

/* --- turning the text around ---------------------------------------------- */
/* Eight lanes: afterwards x[i] holds bit i of every byte, a byte for all eight. */
TARGET static inline __attribute__((always_inline)) void NAME(turn_bits)(U *x) {
    const U zero = {0};
#pragma GCC unroll 3
    for (int s = 4; s; s /= 2) {
        const U low = zero + (s == 4 ? 0x0f0f0f0f0f0f0f0fu : s == 2 ? 0x3333333333333333u : 0x5555555555555555u);
#pragma GCC unroll 8
        for (int i = 0; i < 8; i++) {
            if (i & s) continue;
            const U a = x[i], b = x[i + s];
            x[i] = PICK(a, b << s, low);
            x[i + s] = PICK(a >> s, b, low);
        }
    }
}

/* VEC rows of VEC bytes change places with the columns; out[i] is the vector number i * apart. */
TARGET static inline __attribute__((always_inline)) void NAME(turn_bytes)(const U *in, U *out, int apart) {
    enum { PARTS = VEC / 16 };
    U part[PARTS][16];
#pragma GCC unroll 16
    for (int i = 0; i < 16; i++) {
#if LEVEL >= 3
        const __m512i a = (__m512i)in[i], b = (__m512i)in[i + 16], c = (__m512i)in[i + 32], d = (__m512i)in[i + 48];
        const __m512i ab = _mm512_shuffle_i32x4(a, b, 0x44), cd = _mm512_shuffle_i32x4(c, d, 0x44), ab2 = _mm512_shuffle_i32x4(a, b, 0xee), cd2 = _mm512_shuffle_i32x4(c, d, 0xee);
        part[0][i] = (U)_mm512_shuffle_i32x4(ab, cd, 0x88), part[1][i] = (U)_mm512_shuffle_i32x4(ab, cd, 0xdd);
        part[2][i] = (U)_mm512_shuffle_i32x4(ab2, cd2, 0x88), part[3][i] = (U)_mm512_shuffle_i32x4(ab2, cd2, 0xdd);
#elif LEVEL == 2
        part[0][i] = (U)_mm256_permute2x128_si256((__m256i)in[i], (__m256i)in[i + 16], 0x20);
        part[1][i] = (U)_mm256_permute2x128_si256((__m256i)in[i], (__m256i)in[i + 16], 0x31);
#else
        part[0][i] = in[i];
#endif
    }
    for (int p = 0; p < PARTS; p++) {
        U a[16], b[16];
#pragma GCC unroll 16
        for (int i = 0; i < 16; i++) a[i] = part[p][i];
#pragma GCC unroll 4
        for (int step = 0; step < 4; step++) { /* like shuffling cards */
#pragma GCC unroll 8
            for (int i = 0; i < 8; i++) b[2 * i] = LOW(a[i], a[i + 8]), b[2 * i + 1] = HIGH(a[i], a[i + 8]);
#pragma GCC unroll 16
            for (int i = 0; i < 16; i++) a[i] = b[i];
        }
#pragma GCC unroll 16
        for (int i = 0; i < 16; i++) out[(p * 16 + i) * apart] = a[i];
    }
}

/* lane[i]: 4 * VEC letters, 4 per byte. */
TARGET static void NAME(turn)(const uint8_t *const *lane, void *text) {
    U bits[8][VEC];
    for (int i = 0; i < VEC; i++) {
        U x[8];
#pragma GCC unroll 8
        for (int j = 0; j < 8; j++) memcpy(&x[j], lane[8 * i + j], VEC);
        NAME(turn_bits)(x);
#pragma GCC unroll 8
        for (int j = 0; j < 8; j++) bits[j][i] = x[j];
    }
    for (int j = 0; j < 8; j++) NAME(turn_bytes)(bits[j], (U *)text + j, 8);
}

/* --- searching ------------------------------------------------------------ */
enum { NAME(SOME) = 64 }; /* columns whose letters are prepared at once */

/* fits[i]: where set number i has the letter of the text. */
TARGET static void NAME(prepare)(const uint8_t *set, int sets, const U *text, int64_t columns, U (*fits)[NAME(SOME)]) {
    const U zero = {0};
    for (int i = 0; i < sets; i++) {
        /* a single letter, as nearly always: whether both bits are right */
        if (!(set[i] & (set[i] - 1)) && set[i]) {
            const U low_not = zero - (set[i] & 5 ? 1 : 0), high_not = zero - (set[i] & 3 ? 1 : 0);
            for (int64_t j = 0; j < columns; j++) fits[i][j] = BOTH(text[2 * j], low_not, text[2 * j + 1], high_not);
            continue;
        }
        const U a = zero - (set[i] & 1), c = zero - (set[i] >> 1 & 1), g = zero - (set[i] >> 2 & 1), t = zero - (set[i] >> 3 & 1);
        for (int64_t j = 0; j < columns; j++) {
            const U low = text[2 * j], high = text[2 * j + 1];
            const U first = PICK(c, a, low), second = PICK(t, g, low);
            fits[i][j] = PICK(second, first, high);
        }
    }
}

/* One cell in all lanes. Going down, `same` says where the cell is not above the one before it on the diagonal. The
 * differences to the cell on the left, `more` and `less` (by one), and to the one above, `not_more` and `less`. */
#define CELL(fit, down_not_more, down_less, more, less) do {                                  \
        const U same = ANY3(fit, down_less, less);                                            \
        const U next_more = OR_BUT(down_less, down_not_more, same), next_less = same & ~down_not_more; \
        down_not_more = ANY_BUT(same, more, less), down_less = more & same;                   \
        more = next_more, less = next_less;                                                   \
    } while (0)

enum { NAME(AT_ONCE) = 4 }; /* columns: so most cells stay in registers */

/* The rows [from, to) of AT_ONCE columns. */
TARGET static inline __attribute__((always_inline)) void NAME(rows)(const U *const *row, int64_t j, U *down, int64_t from, int64_t to, U *more, U *less) {
    for (int64_t i = from; i < to; i++) {
        const U *fit = row[i] + j;
        U down_not_more = down[2 * i], down_less = down[2 * i + 1];
#pragma GCC unroll 4
        for (int c = 0; c < NAME(AT_ONCE); c++) CELL(fit[c], down_not_more, down_less, more[c], less[c]);
        down[2 * i] = down_not_more, down[2 * i + 1] = down_less;
    }
}

/* Numbers with a vector for each bit, for the last row: its cost less k + 1, so negative where that is at most k. */
enum { NAME(MOST_BITS) = 40 };
typedef struct {
    U bit[NAME(MOST_BITS)];
    int bits;
} NAME(Value);

TARGET static inline __attribute__((always_inline)) void NAME(change)(NAME(Value) *v, U more, U less) {
    U carry = more | less;
    for (int b = 0; b < v->bits; b++) {
        const U old = v->bit[b];
        v->bit[b] = old ^ carry;
        carry &= old ^ less;
    }
}

TARGET static void NAME(add)(NAME(Value) *v, uint64_t x) {
    U carry = {0};
    for (int b = 0; b < v->bits; b++) {
        const U old = v->bit[b], one = (U){0} - (x >> b & 1);
        v->bit[b] = old ^ one ^ carry;
        carry = (old & one) | (carry & (old | one));
    }
}

TARGET static inline __attribute__((always_inline)) bool NAME(any)(U x) {
#if LEVEL >= 3
    return _mm512_test_epi64_mask((__m512i)x, (__m512i)x);
#elif LEVEL == 2
    return !_mm256_testz_si256((__m256i)x, (__m256i)x);
#else
    return x[0] | x[1];
#endif
}

/* Only the rows that can hold a cost of at most k in some lane, and up to STEP more, are computed (Ukkonen, Information and
 * Control 1985): whatever the cells below them are, they lead to no hit. */
TARGET static void NAME(find)(const Query *q, int64_t k, const void *text, int64_t from, int64_t to, void *hits, void *memory) {
    enum { STEP = 8, AT_ONCE = NAME(AT_ONCE) };
    const U zero = {0};
    const int64_t m = q->m;
    uint8_t set[16];
    int8_t number[16];
    int sets = 0;
    memset(number, -1, sizeof number);
    U (*fits)[NAME(SOME)] = memory, *down = (U *)memory + 16 * NAME(SOME);
    const U **row = (const U **)(void *)(down + 2 * m);
    for (int64_t i = 0; i < m; i++) {
        const int s = q->set[i] & 15;
        if (number[s] < 0) number[s] = (int8_t)sets, set[sets++] = (uint8_t)s;
        row[i] = fits[number[s]];
        down[2 * i] = down[2 * i + 1] = zero;
    }
    int64_t last = min64(k + STEP, m); /* the rows that are computed */
    NAME(Value) value = {.bits = 2};
    while (max64(m - k, k + 1) >> (value.bits - 1)) value.bits++;
    NAME(add)(&value, (uint64_t)(last - k - 1));
    U *hit = (U *)hits;
    for (int64_t start = from; start < to; start += NAME(SOME)) {
        const int64_t columns = min64(to - start, NAME(SOME));
        NAME(prepare)(set, sets, (const U *)text + 2 * start, columns, fits);
        for (int64_t j = 0; j < columns; j += AT_ONCE) {
            U more[AT_ONCE], less[AT_ONCE], found = zero;
#pragma GCC unroll 4
            for (int c = 0; c < AT_ONCE; c++) more[c] = less[c] = zero;
            NAME(rows)(row, j, down, 0, last, more, less);
            if (last < m) {
                for (;;) {
                    NAME(Value) now = value;
                    found = zero;
                    for (int c = 0; c < AT_ONCE; c++) NAME(change)(&now, more[c], less[c]), found |= now.bit[now.bits - 1];
                    if (last == m || !NAME(any)(found)) {
                        value = now;
                        break;
                    }
                    /* Now the next rows count, too. Before these columns each of their cells had one more than that above. */
                    const int64_t next = min64(last + STEP, m);
                    NAME(add)(&value, (uint64_t)(next - last));
                    for (int64_t i = 2 * last; i < 2 * next; i++) down[i] = zero;
                    NAME(rows)(row, j, down, last, next, more, less);
                    last = next;
                }
                if (last < m) found = zero;
            } else {
#pragma GCC unroll 4
                for (int c = 0; c < AT_ONCE; c++) NAME(change)(&value, more[c], less[c]), found |= value.bit[value.bits - 1];
            }
            if (j % PLANES_GROUP) *hit++ |= found;
            else *hit = found;
        }
        while (last > k + 2 * STEP) { /* the last rows can be left out if all of them cost more than k everywhere */
            NAME(Value) above = value;
            U found = above.bit[above.bits - 1];
            for (int64_t i = last - 1; i >= last - STEP; i--) {
                NAME(change)(&above, down[2 * i + 1], ~(down[2 * i] | down[2 * i + 1]));
                found |= above.bit[above.bits - 1];
            }
            if (NAME(any)(found)) break;
            value = above, last -= STEP;
        }
    }
}
#undef CELL
#undef U
#undef THREE
#undef ANY3
#undef OR_BUT
#undef ANY_BUT
#undef PICK
#undef BOTH
#undef LOW
#undef HIGH
