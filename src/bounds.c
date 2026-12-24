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

Bounds bounds_make(const Query *const *q, int n, int64_t k, int letters, int slack, int level) {
    Bounds b = {.letters = letters, .width = n <= 16 ? 16 : n <= 32 ? 32 : 64};
    bool right = q[0]->anchor.right;
    size_t size = (size_t)b.width << 2 * letters;
    b.memory = xmalloc_large(size * BOUNDS_WORDS + 64);
    uint8_t *table = (uint8_t *)b.memory + (64 - (uintptr_t)b.memory % 64); /* an entry must not lie in two cache lines */
    /* the largest sum, 128 + 2 * (limit + 1), still fits into a byte */
    int unit = (int)min64(62 / max64(k, 1), 16), limit = (int)k * unit;
    /* found by trying: at the first and at the second border */
    const Price prices[BOUNDS_WORDS - 1] = {{unit / 2, unit / 8}, {unit * 3 / 8, 0}};
    void (*make)(const Plan *, uint8_t *, const Query *const *, int) = make_lanes_16;
    int lanes = 16;
#if defined(__x86_64__)
    if (level >= 2 && b.width >= 32) make = make_lanes_32, lanes = 32;
    if (level >= 3 && b.width == 64) make = make_lanes_64, lanes = 64;
#endif
    (void)level;
    for (int w = 0; w < BOUNDS_WORDS; w++, table += size) { /* counted from the exact letters on */
        b.table[right ? BOUNDS_WORDS - 1 - w : w] = table;
        Plan plan = {.unit = unit, .limit = limit, .k = (int)k, .slack = slack, .from = w * letters, .letters = letters, .last = w == BOUNDS_WORDS - 1, .backwards = right,
                     .add = w ? 0 : 127 - limit, .width = b.width};
        if (w) plan.before = prices[w - 1];
        if (!plan.last) plan.after = prices[w];
        for (int lane = 0; lane < b.width; lane += lanes) /* perhaps without any query: then all are NEVER */
            make(&plan, table + lane, q + min64(lane, n), (int)max64(min64(n - lane, lanes), 0));
    }
    return b;
}

void bounds_free(Bounds *b) {
    xfree(b->memory);
}

/* From many random places for 64 queries of 14 to 32 letters: three letters more, up to those that the words can hold, are
 * worth as much as one error less, and two letters of slack as one error more. */
double bounds_guess(double query_letters, int64_t k, int letters, int slack) {
    static const double power[] = {9, 8.5, 7.6, 5.84, 4.2, 2.86, 1.75, 1.03, .42, .13, .03, 0}; /* 1 / 10^this for 20 letters and so many errors */
    double most = BOUNDS_WORDS * letters + .5 + .9 * slack, errors = (double)k + (20 - fmin(query_letters, most)) / 3 + .47 * slack;
    errors = fmin(fmax(errors, 0), 10.99);
    int whole = (int)errors;
    return exp10(-(power[whole] + (power[whole + 1] - power[whole]) * (errors - whole)));
}

/* --- looking -------------------------------------------------------------- */
/* One place after the other; MASK gives the top bits of the sum of three entries. The number of letters is a constant
 * for the compiler, and entries are found without multiplying: that makes it twice as fast. */
#define COMPILE_LETTERS(NAME, TARGET, WIDTH, MASK, LETTERS)                                                                              \
    TARGET static int64_t NAME##_##LETTERS(const Bounds *b, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n, BoundsFound *out) { \
        const uint8_t *t0 = b->table[0], *t1 = b->table[1], *t2 = b->table[2];                                                           \
        const uint64_t entry = ((1ull << 2 * LETTERS) - 1) * WIDTH;                                                                      \
        BoundsFound *next = out;                                                                                                         \
        packed += from / 4;                                                                                                              \
        for (const uint32_t *end = place + n; place < end; place++) {                                                                    \
            uint64_t x = genome_letters29(packed, (uint64_t)(from % 4) + *place);                                                        \
            if (LETTERS == 7 && WIDTH > 16) { /* tables of 1.5 or 3 MB */                                                                \
                uint64_t y = genome_letters29(packed, (uint64_t)(from % 4) + place[AHEAD]);                                              \
                __builtin_prefetch(t0 + (y * WIDTH & entry));                                                                            \
                __builtin_prefetch(t1 + (y >> (2 * LETTERS - SHIFT_OF(WIDTH)) & entry));                                                 \
                __builtin_prefetch(t2 + (y >> (4 * LETTERS - SHIFT_OF(WIDTH)) & entry));                                                 \
            }                                                                                                                            \
            uint64_t may = MASK(t0 + (x * WIDTH & entry), t1 + (x >> (2 * LETTERS - SHIFT_OF(WIDTH)) & entry), t2 + (x >> (4 * LETTERS - SHIFT_OF(WIDTH)) & entry)); \
            *next = (BoundsFound){may, *place};                                                                                          \
            next += may != 0;                                                                                                            \
        }                                                                                                                                \
        return next - out;                                                                                                               \
    }
enum { AHEAD = 12 }; /* places */
_Static_assert((int)AHEAD <= (int)BOUNDS_ROOM, "bounds_look says how much room it needs");
#define SHIFT_OF(WIDTH) (WIDTH == 16 ? 4 : WIDTH == 32 ? 5 : 6)
typedef int64_t (*LookFn)(const Bounds *b, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n, BoundsFound *out);
#define COMPILE_LOOK(NAME, TARGET, WIDTH, MASK)                                                                                          \
    COMPILE_LETTERS(NAME, TARGET, WIDTH, MASK, 6)                                                                                        \
    COMPILE_LETTERS(NAME, TARGET, WIDTH, MASK, 7)                                                                                        \
    static const LookFn NAME[2] = {NAME##_6, NAME##_7};

ALWAYS_INLINE uint64_t mask8(const uint8_t *a, const uint8_t *b, const uint8_t *c) {
    uint64_t x, y, z;
    memcpy(&x, a, 8), memcpy(&y, b, 8), memcpy(&z, c, 8);
    return (~(x + y + z) >> 7 & 0x0101010101010101u) * 0x0102040810204080u >> 56;
}
ALWAYS_INLINE uint64_t mask16(const uint8_t *a, const uint8_t *b, const uint8_t *c) { return mask8(a, b, c) | mask8(a + 8, b + 8, c + 8) << 8; }
ALWAYS_INLINE uint64_t mask32(const uint8_t *a, const uint8_t *b, const uint8_t *c) { return mask16(a, b, c) | mask16(a + 16, b + 16, c + 16) << 16; }
ALWAYS_INLINE uint64_t mask64(const uint8_t *a, const uint8_t *b, const uint8_t *c) { return mask32(a, b, c) | mask32(a + 32, b + 32, c + 32) << 32; }
COMPILE_LOOK(look16_plain, , 16, mask16)
COMPILE_LOOK(look32_plain, , 32, mask32)
COMPILE_LOOK(look64_plain, , 64, mask64)

#if defined(__x86_64__)
ALWAYS_INLINE uint64_t mask16_sse(const uint8_t *a, const uint8_t *b, const uint8_t *c) {
    __m128i x = _mm_loadu_si128((const __m128i *)(const void *)a), y = _mm_loadu_si128((const __m128i *)(const void *)b);
    x = _mm_add_epi8(_mm_add_epi8(x, y), _mm_loadu_si128((const __m128i *)(const void *)c));
    return (uint64_t)_mm_movemask_epi8(x) ^ 0xffff;
}
ALWAYS_INLINE uint64_t mask32_sse(const uint8_t *a, const uint8_t *b, const uint8_t *c) { return mask16_sse(a, b, c) | mask16_sse(a + 16, b + 16, c + 16) << 16; }
ALWAYS_INLINE uint64_t mask64_sse(const uint8_t *a, const uint8_t *b, const uint8_t *c) { return mask32_sse(a, b, c) | mask32_sse(a + 32, b + 32, c + 32) << 32; }
COMPILE_LOOK(look16_sse, , 16, mask16_sse)
COMPILE_LOOK(look32_sse, , 32, mask32_sse)
COMPILE_LOOK(look64_sse, , 64, mask64_sse)

#define AVX2 __attribute__((target("avx2,bmi2")))
AVX2 ALWAYS_INLINE uint64_t mask32_avx2(const uint8_t *a, const uint8_t *b, const uint8_t *c) {
    __m256i x = _mm256_loadu_si256((const __m256i *)(const void *)a), y = _mm256_loadu_si256((const __m256i *)(const void *)b);
    x = _mm256_add_epi8(_mm256_add_epi8(x, y), _mm256_loadu_si256((const __m256i *)(const void *)c));
    return (uint32_t)~_mm256_movemask_epi8(x);
}
AVX2 ALWAYS_INLINE uint64_t mask64_avx2(const uint8_t *a, const uint8_t *b, const uint8_t *c) { return mask32_avx2(a, b, c) | mask32_avx2(a + 32, b + 32, c + 32) << 32; }
COMPILE_LOOK(look32_avx2, AVX2, 32, mask32_avx2)
COMPILE_LOOK(look64_avx2, AVX2, 64, mask64_avx2)

#define AVX512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
AVX512 ALWAYS_INLINE uint64_t mask64_avx512(const uint8_t *a, const uint8_t *b, const uint8_t *c) {
    __m512i x = _mm512_add_epi8(_mm512_add_epi8(_mm512_loadu_si512(a), _mm512_loadu_si512(b)), _mm512_loadu_si512(c));
    return ~(uint64_t)_mm512_movepi8_mask(x);
}
COMPILE_LOOK(look64_avx512, AVX512, 64, mask64_avx512)
#endif

int64_t bounds_look(const Bounds *b, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n, int level, BoundsFound *out) {
    const LookFn *look = b->width == 16 ? look16_plain : b->width == 32 ? look32_plain : look64_plain;
#if defined(__x86_64__)
    if (level >= 1) look = b->width == 16 ? look16_sse : b->width == 32 ? look32_sse : look64_sse;
    if (level >= 2 && b->width >= 32) look = b->width == 32 ? look32_avx2 : look64_avx2;
    if (level >= 3 && b->width == 64) look = look64_avx512;
#endif
    (void)level;
    return look[b->letters - BOUNDS_LEAST_LETTERS](b, packed, from, place, n, out);
}
