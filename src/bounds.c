/* See bounds.h. */
#include "bounds.h"
#include "genome.h"
#include "util.h"
#include <math.h>
#include <string.h>

/* --- the tables ----------------------------------------------------------- */
#define ALWAYS_INLINE static inline __attribute__((always_inline))
enum { MOST_ROWS = 40, NEVER = 127 }; /* NEVER: more than any sum of interest; one error more still fits into a byte */

/* What a shift costs at a border between words: more letters of the query than of the text, or fewer. */
typedef struct {
    int more, fewer;
} Price;
ALWAYS_INLINE int price(Price p, int shift, int slack) { return shift > slack ? p.more * (shift - slack) : shift < 0 ? -p.fewer * shift : 0; }

/* How to make the table of one word. */
typedef struct {
    int unit, limit, k;   /* an error counts `unit`, so that parts of one can be reckoned with */
    int slack;            /* the text may begin so many letters behind the query's */
    int from, letters;    /* the word, counted from the exact letters on */
    bool last, backwards; /* backwards: its first letter is the one with the highest number */
    Price before, after;  /* at its beginning, unless it is the first, and at its end, unless it is the last */
    int add;              /* to every entry */
    int width;            /* bytes per entry */
} Plan;

static int64_t open_letters(const Query *q) { return q->m - q->exact_start - q->exact_end; }

#if defined(__x86_64__)
#include <immintrin.h>
#define BYTES 16
#define TARGET
#define LEAST(a, b) ((NAME(Bytes))_mm_min_epu8((__m128i)(a), (__m128i)(b)))
#define NAME(x) x##_16
#include "bounds_template.h"
#undef BYTES
#undef TARGET
#undef LEAST
#undef NAME
#define BYTES 32
#define TARGET __attribute__((target("avx2")))
#define LEAST(a, b) ((NAME(Bytes))_mm256_min_epu8((__m256i)(a), (__m256i)(b)))
#define NAME(x) x##_32
#include "bounds_template.h"
#undef BYTES
#undef TARGET
#undef LEAST
#undef NAME
#define BYTES 64
#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl")))
#define LEAST(a, b) ((NAME(Bytes))_mm512_min_epu8((__m512i)(a), (__m512i)(b)))
#define NAME(x) x##_64
#include "bounds_template.h"
#else
#define BYTES 16
#define TARGET
typedef uint8_t Pair __attribute__((vector_size(16), aligned(16)));
static inline Pair least_of(Pair a, Pair b) {
    Pair smaller = (Pair)(a < b);
    return (a & smaller) | (b & ~smaller);
}
#define LEAST(a, b) least_of(a, b)
#define NAME(x) x##_16
#include "bounds_template.h"
#endif

/* Letters of the words of the second look, counted from the exact letters on. */
static const int again_letters[BOUNDS_WORDS_AGAIN] = {5, 6, 6, 6};
enum { AGAIN_LETTERS = 23 };

typedef struct {
    const Query *const *q;
    int n, level;
    Plan plan; /* what is the same for all words */
} Making;

/* The tables for `words` words of so many letters, one behind the other in memory; returns the end. */
static uint8_t *make_words(Making m, int words, const int *letters, const Price *price, uint8_t *memory, const uint8_t **table) {
    void (*make)(const Plan *, uint8_t *, const Query *const *, int) = make_lanes_16;
    int lanes = 16, width = m.plan.width;
#if defined(__x86_64__)
    if (m.level >= 2 && width >= 32) make = make_lanes_32, lanes = 32;
    if (m.level >= 3 && width == 64) make = make_lanes_64, lanes = 64;
#endif
    for (int w = 0, from = 0; w < words; from += letters[w++]) {
        Plan plan = m.plan;
        plan.from = from, plan.letters = letters[w], plan.last = w == words - 1, plan.add = w ? 0 : 127 - plan.limit;
        if (w) plan.before = price[w - 1];
        if (!plan.last) plan.after = price[w];
        for (int lane = 0; lane < width; lane += lanes) /* perhaps without any query: then all are NEVER */
            make(&plan, memory + lane, m.q + min64(lane, m.n), (int)max64(min64(m.n - lane, lanes), 0));
        table[w] = memory;
        memory += (size_t)width << 2 * letters[w];
    }
    return memory;
}

size_t bounds_size(int width, int letters, bool again) {
    size_t entries = (size_t)BOUNDS_WORDS << 2 * letters;
    for (int w = 0; again && w < BOUNDS_WORDS_AGAIN; w++) entries += (size_t)1 << 2 * again_letters[w];
    return entries * (size_t)width;
}

Bounds bounds_make(const Query *const *q, int n, int64_t k, int letters, int slack, bool again, int level) {
    Bounds b = {.letters = letters, .width = n <= 16 ? 16 : n <= 32 ? 32 : 64, .right = q[0]->anchor.right};
    b.memory = xmalloc_large(bounds_size(b.width, letters, again) + 64);
    uint8_t *memory = (uint8_t *)b.memory + (64 - (uintptr_t)b.memory % 64); /* an entry must not lie in two cache lines */
    /* the largest sum of three, 128 + 2 * (limit + 1), still fits into a byte; that of four is added up with care */
    int unit = (int)min64(62 / max64(k, 1), 16), limit = (int)k * unit;
    Making m = {q, n, level, {.unit = unit, .limit = limit, .k = (int)k, .slack = slack, .backwards = b.right, .width = b.width}};
    int64_t shortest = INT64_MAX;
    for (int i = 0; i < n; i++) shortest = min64(shortest, open_letters(q[i]));
    /* Prices found by trying. Queries that end within the words want a higher one at the second border. */
    const Price first[BOUNDS_WORDS - 1] = {{unit / 2, unit / 8}, {shortest - slack <= BOUNDS_WORDS * letters ? unit / 2 : unit * 3 / 8, 0}};
    const Price second[BOUNDS_WORDS_AGAIN - 1] = {{unit / 2, unit / 8}, {unit * 3 / 8, 0}, {unit * 3 / 8, 0}};
    const uint8_t *table[BOUNDS_WORDS];
    memory = make_words(m, BOUNDS_WORDS, (int[BOUNDS_WORDS]){letters, letters, letters}, first, memory, table);
    for (int w = 0; w < BOUNDS_WORDS; w++) b.table[b.right ? BOUNDS_WORDS - 1 - w : w] = table[w];
    if (again) make_words(m, BOUNDS_WORDS_AGAIN, again_letters, second, memory, b.again);
    return b;
}

void bounds_free(Bounds *b) {
    xfree(b->memory);
}

/* Fitted to 100,000 random places for 64 queries of 12 to 32 letters each, up to 10 errors; mostly right within a factor
 * of 1.5. Some letters more, up to those that the words can hold, are worth as much as one error less, and letters of
 * slack as a part of one more. */
double bounds_guess(double query_letters, int64_t k, int letters, int slack, bool again) {
    typedef struct {
        double per_error, most, most_slack, per_slack; /* letters; letters, and more for each of slack; errors */
        double power[12]; /* 1 / 10^this for 20 letters and so many errors */
    } Fit;
    static const Fit fitted[2][2] = {{{3.13, 18.75, .83, .48, {9, 8.5, 7.6, 5.09, 3.97, 2.72, 1.68, .89, .37, .13, .01, 0}},
                       {3.1, 21.74, .87, .48, {9, 8.5, 7.6, 5.29, 4.17, 2.91, 1.87, 1.04, .44, .18, .02, 0}}},
                      {{3.47, 23.54, .7, .44, {9, 8.5, 7.6, 5.46, 4.16, 2.84, 1.73, .88, .35, .13, .01, 0}},
                       {3.03, 23.14, .7, .45, {9, 8.5, 7.6, 4.65, 4.65, 3.33, 2.12, 1.14, .48, .2, .01, 0}}}};
    const Fit *f = &fitted[again][letters - BOUNDS_LEAST_LETTERS];
    double errors = (double)k + (20 - fmin(query_letters, f->most + f->most_slack * slack)) / f->per_error + f->per_slack * slack;
    errors = fmin(fmax(errors, 0), 10.99);
    int whole = (int)errors;
    return exp10(-(f->power[whole] + (f->power[whole + 1] - f->power[whole]) * (errors - whole)));
}

/* --- looking -------------------------------------------------------------- */
/* Where the entry for a word stands in its table: the word is `letters` letters of x behind the first `start`. */
#define SHIFT_OF(WIDTH) (WIDTH == 16 ? 4 : WIDTH == 32 ? 5 : 6)
ALWAYS_INLINE uint64_t entry_at(uint64_t x, int start, int letters, int width) {
    int shift = 2 * start - SHIFT_OF(width);
    return (shift < 0 ? x << -shift : x >> shift) & ((1ull << 2 * letters) - 1) * (uint64_t)width;
}
#define FETCH(t, x, start, letters, width) __builtin_prefetch((t) + entry_at(x, start, letters, width))

/* One place after the other; MASK gives 1 where the sum of the entries is below 128. The number of letters is a constant
 * for the compiler, and entries are found without multiplying: that makes it twice as fast. */
#define COMPILE_LETTERS(NAME, TARGET, WIDTH, MASK, LETTERS)                                                                              \
    TARGET static int64_t NAME##_##LETTERS(const Bounds *b, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n, BoundsFound *out) { \
        const uint8_t *t0 = b->table[0], *t1 = b->table[1], *t2 = b->table[2];                                                           \
        BoundsFound *next = out;                                                                                                         \
        packed += from / 4;                                                                                                              \
        for (const uint32_t *end = place + n; place < end; place++) {                                                                    \
            uint64_t x = genome_letters29(packed, (int64_t)(from % 4) + *place);                                                         \
            if (LETTERS == 7 && WIDTH > 16) { /* tables of 1.5 or 3 MB */                                                                \
                uint64_t y = genome_letters29(packed, (int64_t)(from % 4) + place[AHEAD]);                                               \
                FETCH(t0, y, 0, LETTERS, WIDTH), FETCH(t1, y, LETTERS, LETTERS, WIDTH), FETCH(t2, y, 2 * LETTERS, LETTERS, WIDTH);       \
            }                                                                                                                            \
            uint64_t may = MASK(t0 + entry_at(x, 0, LETTERS, WIDTH), t1 + entry_at(x, LETTERS, LETTERS, WIDTH), t2 + entry_at(x, 2 * LETTERS, LETTERS, WIDTH), NULL); \
            *next = (BoundsFound){may, *place};                                                                                          \
            next += may != 0;                                                                                                            \
        }                                                                                                                                \
        return next - out;                                                                                                               \
    }
/* The second look at what the first one has found. S0 to S3: where the words begin in the text. */
#define COMPILE_AGAIN(NAME, TARGET, WIDTH, MASK, S0, S1, S2, S3)                                                                         \
    TARGET static int64_t NAME(const Bounds *b, const uint8_t *packed, int64_t from, BoundsFound *found, int64_t n) {                    \
        const uint8_t *t0 = b->again[0], *t1 = b->again[1], *t2 = b->again[2], *t3 = b->again[3];                                        \
        BoundsFound *next = found;                                                                                                       \
        packed += from / 4;                                                                                                              \
        for (const BoundsFound *f = found, *end = found + n; f < end; f++) {                                                             \
            uint64_t x = genome_letters29(packed, (int64_t)(from % 4) + f->place);                                                       \
            if (WIDTH == 64) { /* 0.8 MB */                                                                                              \
                uint64_t y = genome_letters29(packed, (int64_t)(from % 4) + (end - f > AHEAD ? f + AHEAD : f)->place);                   \
                FETCH(t0, y, S0, 5, WIDTH), FETCH(t1, y, S1, 6, WIDTH), FETCH(t2, y, S2, 6, WIDTH), FETCH(t3, y, S3, 6, WIDTH);          \
            }                                                                                                                            \
            uint64_t may = f->queries & MASK(t0 + entry_at(x, S0, 5, WIDTH), t1 + entry_at(x, S1, 6, WIDTH), t2 + entry_at(x, S2, 6, WIDTH), t3 + entry_at(x, S3, 6, WIDTH)); \
            *next = (BoundsFound){may, f->place};                                                                                        \
            next += may != 0;                                                                                                            \
        }                                                                                                                                \
        return next - found;                                                                                                             \
    }
enum { AHEAD = 12 }; /* places */
_Static_assert((int)AHEAD <= (int)BOUNDS_ROOM, "bounds_look says how much room it needs");
typedef int64_t (*LookFn)(const Bounds *b, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n, BoundsFound *out);
typedef int64_t (*AgainFn)(const Bounds *b, const uint8_t *packed, int64_t from, BoundsFound *found, int64_t n);
typedef struct {
    LookFn first[2]; /* words of 6 or 7 letters */
    AgainFn again[2]; /* exact letters on the left (or none), or on the right */
} Looks;
#define COMPILE_LOOK(NAME, TARGET, WIDTH, MASK)                                                                                          \
    COMPILE_LETTERS(NAME, TARGET, WIDTH, MASK, 6)                                                                                        \
    COMPILE_LETTERS(NAME, TARGET, WIDTH, MASK, 7)                                                                                        \
    COMPILE_AGAIN(NAME##_left, TARGET, WIDTH, MASK, 0, 5, 11, 17)                                                                        \
    COMPILE_AGAIN(NAME##_right, TARGET, WIDTH, MASK, 18, 12, 6, 0)                                                                       \
    static const Looks NAME = {{NAME##_6, NAME##_7}, {NAME##_left, NAME##_right}};

/* The sums of three entries fit into a byte. A fourth one (or NULL) is added so that sums stay above 127 once they are. */
ALWAYS_INLINE uint64_t mask8(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) {
    const uint64_t tops = 0x8080808080808080u;
    uint64_t x, y, z;
    memcpy(&x, a, 8), memcpy(&y, b, 8), memcpy(&z, c, 8);
    x += y + z;
    if (d) memcpy(&y, d, 8), x |= (x & ~tops) + y;
    return (~x >> 7 & 0x0101010101010101u) * 0x0102040810204080u >> 56;
}
#define HALVES(mask, bytes) (mask(a, b, c, d) | mask(a + bytes, b + bytes, c + bytes, d ? d + bytes : NULL) << bytes)
ALWAYS_INLINE uint64_t mask16(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) { return HALVES(mask8, 8); }
ALWAYS_INLINE uint64_t mask32(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) { return HALVES(mask16, 16); }
ALWAYS_INLINE uint64_t mask64(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) { return HALVES(mask32, 32); }
COMPILE_LOOK(look16_plain, , 16, mask16)
COMPILE_LOOK(look32_plain, , 32, mask32)
COMPILE_LOOK(look64_plain, , 64, mask64)

#if defined(__x86_64__)
#define LOAD128(p) _mm_loadu_si128((const __m128i *)(const void *)(p))
ALWAYS_INLINE uint64_t mask16_sse(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) {
    __m128i x = _mm_add_epi8(_mm_add_epi8(LOAD128(a), LOAD128(b)), LOAD128(c));
    if (d) x = _mm_adds_epu8(x, LOAD128(d));
    return (uint64_t)_mm_movemask_epi8(x) ^ 0xffff;
}
ALWAYS_INLINE uint64_t mask32_sse(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) { return HALVES(mask16_sse, 16); }
ALWAYS_INLINE uint64_t mask64_sse(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) { return HALVES(mask32_sse, 32); }
COMPILE_LOOK(look16_sse, , 16, mask16_sse)
COMPILE_LOOK(look32_sse, , 32, mask32_sse)
COMPILE_LOOK(look64_sse, , 64, mask64_sse)

#define AVX2 __attribute__((target("avx2,bmi2")))
#define LOAD256(p) _mm256_loadu_si256((const __m256i *)(const void *)(p))
AVX2 ALWAYS_INLINE uint64_t mask32_avx2(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) {
    __m256i x = _mm256_add_epi8(_mm256_add_epi8(LOAD256(a), LOAD256(b)), LOAD256(c));
    if (d) x = _mm256_adds_epu8(x, LOAD256(d));
    return (uint32_t)~_mm256_movemask_epi8(x);
}
AVX2 ALWAYS_INLINE uint64_t mask64_avx2(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) { return HALVES(mask32_avx2, 32); }
COMPILE_LOOK(look32_avx2, AVX2, 32, mask32_avx2)
COMPILE_LOOK(look64_avx2, AVX2, 64, mask64_avx2)

#define AVX512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
AVX512 ALWAYS_INLINE uint64_t mask64_avx512(const uint8_t *a, const uint8_t *b, const uint8_t *c, const uint8_t *d) {
    __m512i x = _mm512_add_epi8(_mm512_add_epi8(_mm512_loadu_si512(a), _mm512_loadu_si512(b)), _mm512_loadu_si512(c));
    if (d) x = _mm512_adds_epu8(x, _mm512_loadu_si512(d));
    return ~(uint64_t)_mm512_movepi8_mask(x);
}
COMPILE_LOOK(look64_avx512, AVX512, 64, mask64_avx512)
#endif

int64_t bounds_look(const Bounds *b, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n, int level, BoundsFound *out) {
    const Looks *look = b->width == 16 ? &look16_plain : b->width == 32 ? &look32_plain : &look64_plain;
#if defined(__x86_64__)
    if (level >= 1) look = b->width == 16 ? &look16_sse : b->width == 32 ? &look32_sse : &look64_sse;
    if (level >= 2 && b->width >= 32) look = b->width == 32 ? &look32_avx2 : &look64_avx2;
    if (level >= 3 && b->width == 64) look = &look64_avx512;
#endif
    (void)level;
    int64_t found = look->first[b->letters - BOUNDS_LEAST_LETTERS](b, packed, from - (b->right ? BOUNDS_WORDS * b->letters : 0), place, n, out);
    return b->again[0] ? look->again[b->right](b, packed, from - (b->right ? AGAIN_LETTERS : 0), out, found) : found;
}
