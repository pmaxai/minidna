/* See anchors.h. */
#include "anchors.h"
#include "genome.h"
#include "util.h"
#include <string.h>

/* The share of random texts that fit to n sets. */
static double share_of(const uint8_t *set, int64_t n) {
    double share = 1;
    for (int64_t i = 0; i < n; i++) share *= __builtin_popcount(set[i]) / 4.;
    return share;
}

static bool choose_right(const Query *q) {
    double left = share_of(q->set, min64(q->exact_start, ANCHOR_MOST_SETS));
    double right = share_of(q->set + q->m - min64(q->exact_end, ANCHOR_MOST_SETS), min64(q->exact_end, ANCHOR_MOST_SETS));
    /* if both are the same, the end on the + strand, which is the start on the other */
    return q->strand ? right < left : right <= left;
}

void anchor_choose(Query *q) {
    q->anchor.right = choose_right(q);
    q->anchor = anchor_of(q, 1, q->anchor.right);
}

Anchor anchor_of(const Query *q, int64_t n, bool right) {
    Anchor a = {.right = right};
    uint8_t all[ANCHOR_MOST_SETS] = {0};
    int64_t letters = 0; /* the same for all queries */
    bool any = false;
    for (int64_t i = 0; i < n; i++) {
        if (!query_has_exact(&q[i]) || q[i].anchor.right != right) continue;
        any = true;
        int64_t exact = right ? q[i].exact_end : q[i].exact_start;
        letters = min64(exact, ANCHOR_MOST_SETS);
        /* the letters next to those that need not be exact */
        const uint8_t *set = right ? q[i].set + q[i].m - exact : q[i].set + exact - letters;
        for (int64_t j = 0; j < letters; j++) all[j] |= set[j];
    }
    if (!any || !letters) return a;
    a.share = share_of(all, letters);
    for (int64_t j = 0; j < letters; j++)
        if (all[j] != 15) a.at[a.sets] = (int8_t)(right ? j : j - letters), a.set[a.sets++] = all[j];
    return a;
}

/* Bits 0, 2, 4, ... moved together. */
static uint64_t even_bits(uint64_t x) {
    x &= 0x5555555555555555u;
    x = (x | x >> 1) & 0x3333333333333333u;
    x = (x | x >> 2) & 0x0f0f0f0f0f0f0f0fu;
    x = (x | x >> 4) & 0x00ff00ff00ff00ffu;
    x = (x | x >> 8) & 0x0000ffff0000ffffu;
    return (x | x >> 16) & 0xffffffffu;
}

/* The low and the high bits of the codes of 64 letters. */
typedef struct {
    uint64_t low, high;
} Planes;

#define ALWAYS_INLINE static inline __attribute__((always_inline))
ALWAYS_INLINE Planes planes_plain(const uint8_t *p) {
    uint64_t x[2];
    memcpy(x, p, sizeof x);
    return (Planes){even_bits(x[0]) | even_bits(x[1]) << 32, even_bits(x[0] >> 1) | even_bits(x[1] >> 1) << 32};
}

/* Which of 64 letters are in the set. */
ALWAYS_INLINE uint64_t fitting(Planes p, uint8_t set) {
    return (set & 1 ? ~p.high & ~p.low : 0) | (set & 2 ? ~p.high & p.low : 0) | (set & 4 ? p.high & ~p.low : 0) | (set & 8 ? p.high & p.low : 0);
}

/* Writes 8 places at a time, because how many there are can't be guessed; room for 8 more is needed. */
ALWAYS_INLINE int64_t write_plain(uint64_t fit, uint32_t base, uint32_t *out) {
    int64_t n = __builtin_popcountll(fit);
    do
        for (int i = 0; i < 8; i++, fit &= fit - 1) *out++ = base + (uint32_t)__builtin_ctzll(fit | 1ull << 63);
    while (fit);
    return n;
}

/* 64 letters after the other; for every set the places that fit in the 64 letters before, here and behind. */
#define COMPILE_FIND(NAME, TARGET, PLANES, WRITE)                                                                                  \
    TARGET static int64_t NAME(const Anchor *a, const uint8_t *packed, int64_t from, int64_t count, uint32_t *out) {               \
        const uint8_t *p = packed + from / 4;                                                                                      \
        uint64_t before[ANCHOR_MOST_SETS], here[ANCHOR_MOST_SETS];                                                                  \
        int64_t n = 0;                                                                                                             \
        for (int j = 0; j < a->sets; j++) before[j] = from ? fitting(PLANES(p - 16), a->set[j]) : 0, here[j] = fitting(PLANES(p), a->set[j]); \
        for (int64_t i = 0; i < count; i += 64) {                                                                                  \
            p += 16;                                                                                                               \
            fetch_ahead(p, 16);                                                                                                    \
            Planes next = PLANES(p);                                                                                               \
            uint64_t all = ~0ull;                                                                                                  \
            for (int j = 0; j < a->sets; j++) {                                                                                    \
                uint64_t behind = fitting(next, a->set[j]);                                                                        \
                int at = a->at[j];                                                                                                 \
                all &= at > 0 ? here[j] >> at | behind << (64 - at) : at < 0 ? here[j] << -at | before[j] >> (64 + at) : here[j];   \
                before[j] = here[j], here[j] = behind;                                                                             \
            }                                                                                                                      \
            n += WRITE(all, (uint32_t)i, out + n);                                                                                 \
        }                                                                                                                          \
        return n;                                                                                                                  \
    }
COMPILE_FIND(find_plain, , planes_plain, write_plain)

static int64_t with_word_plain(const uint32_t *bits, uint32_t mask, const uint8_t *packed, int64_t base, uint32_t *place, int64_t n) {
    int64_t kept = 0;
    for (int64_t i = 0; i < n; i++) {
        uint32_t x = place[i], w = (uint32_t)genome_letters29(packed, base + x) & mask;
        place[kept] = x;
        kept += bits[w / 32] >> w % 32 & 1;
    }
    return kept;
}

#if defined(__x86_64__)
#include <immintrin.h>
#define BMI2 __attribute__((target("bmi2")))
BMI2 ALWAYS_INLINE Planes planes_bmi2(const uint8_t *p) {
    const uint64_t even = 0x5555555555555555u;
    uint64_t x[2];
    memcpy(x, p, sizeof x);
    return (Planes){_pext_u64(x[0], even) | _pext_u64(x[1], even) << 32, _pext_u64(x[0], ~even) | _pext_u64(x[1], ~even) << 32};
}
COMPILE_FIND(find_bmi2, BMI2, planes_bmi2, write_plain)

#define AVX512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
#define LEVEL4 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,avx512vbmi,avx512vbmi2,bmi2")))
LEVEL4 ALWAYS_INLINE int64_t write_vbmi2(uint64_t fit, uint32_t base, uint32_t *out) {
    const __m512i numbers = _mm512_set_epi8(63, 62, 61, 60, 59, 58, 57, 56, 55, 54, 53, 52, 51, 50, 49, 48, 47, 46, 45, 44, 43, 42, 41, 40, 39, 38, 37,
                                            36, 35, 34, 33, 32, 31, 30, 29, 28, 27, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10,
                                            9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    __m512i some = _mm512_maskz_compress_epi8(fit, numbers);
    int64_t n = __builtin_popcountll(fit), i = 0;
    do { /* once, nearly always */
        _mm512_storeu_si512(out + i, _mm512_add_epi32(_mm512_cvtepu8_epi32(_mm512_castsi512_si128(some)), _mm512_set1_epi32((int)base)));
        some = _mm512_shuffle_i64x2(some, some, 0x39);
        i += 16;
    } while (i < n);
    return n;
}

AVX512 ALWAYS_INLINE int64_t write_avx512(uint64_t fit, uint32_t base, uint32_t *out) {
    __m512i x = _mm512_add_epi32(_mm512_set1_epi32((int)base), _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15));
    int64_t n = 0;
    for (int i = 0; i < 4; i++, fit >>= 16, x = _mm512_add_epi32(x, _mm512_set1_epi32(16))) {
        _mm512_storeu_si512(out + n, _mm512_maskz_compress_epi32((__mmask16)fit, x));
        n += __builtin_popcount((uint16_t)fit);
    }
    return n;
}

/* The 64 bits that begin `move` bits behind those of `low` and go on in `high`. */
LEVEL4 ALWAYS_INLINE __m512i moved_vbmi2(__m512i low, __m512i high, __m512i move) { return _mm512_shrdv_epi64(low, high, move); }
AVX512 ALWAYS_INLINE __m512i moved_avx512(__m512i low, __m512i high, __m512i move) {
    return _mm512_or_si512(_mm512_srlv_epi64(low, move), _mm512_sllv_epi64(high, _mm512_sub_epi64(_mm512_set1_epi64(64), move)));
}

/* 256 letters at a time, without taking their bits apart first. */
#define COMPILE_FIND_512(NAME, TARGET, MOVED, WRITE)                                                                               \
    TARGET static int64_t NAME(const Anchor *a, const uint8_t *packed, int64_t from, int64_t count, uint32_t *out) {               \
        __m512i fits[ANCHOR_MOST_SETS][4]; /* all ones for each letter in the set */                                               \
        const uint8_t *start[ANCHOR_MOST_SETS];                                                                                    \
        __m512i move[ANCHOR_MOST_SETS];                                                                                            \
        for (int j = 0; j < a->sets; j++) {                                                                                        \
            for (int c = 0; c < 4; c++) fits[j][c] = _mm512_set1_epi64(a->set[j] >> c & 1 ? -1 : 0);                               \
            start[j] = packed + (from + a->at[j]) / 4;                                                                             \
            move[j] = _mm512_set1_epi64((from + a->at[j]) % 4 * 2);                                                                \
        }                                                                                                                          \
        const uint64_t even = 0x5555555555555555u;                                                                                 \
        int64_t n = 0;                                                                                                             \
        for (int64_t i = 0; i < count; i += 256) {                                                                                 \
            __m512i all = _mm512_set1_epi64((int64_t)even);                                                                        \
            for (int j = 0; j < a->sets; j++) {                                                                                    \
                const uint8_t *p = start[j] + i / 4;                                                                               \
                fetch_ahead(p, 64);                                                                                                \
                __m512i low = MOVED(_mm512_loadu_si512(p), _mm512_loadu_si512(p + 8), move[j]), high = _mm512_srli_epi64(low, 1);  \
                /* 0xca: a ? b : c */                                                                                              \
                __m512i if_high = _mm512_ternarylogic_epi64(low, fits[j][3], fits[j][2], 0xca);                                    \
                __m512i if_low = _mm512_ternarylogic_epi64(low, fits[j][1], fits[j][0], 0xca);                                     \
                all = _mm512_and_si512(all, _mm512_ternarylogic_epi64(high, if_high, if_low, 0xca));                               \
            }                                                                                                                      \
            uint64_t x[8];                                                                                                         \
            _mm512_storeu_si512(x, all);                                                                                           \
            for (int w = 0; w < 4 && i + w * 64 < count; w++)                                                                      \
                n += WRITE(_pext_u64(x[2 * w], even) | _pext_u64(x[2 * w + 1], even) << 32, (uint32_t)(i + w * 64), out + n);      \
        }                                                                                                                          \
        return n;                                                                                                                  \
    }
COMPILE_FIND_512(find_vbmi2, LEVEL4, moved_vbmi2, write_vbmi2)
COMPILE_FIND_512(find_avx512, AVX512, moved_avx512, write_avx512)

/* The 4 bytes from each place on: loaded one by one, or with VBMI picked out of 128 bytes that nearly always hold all of them. */
AVX512 ALWAYS_INLINE __m512i texts_gathered(const uint8_t *p, __m512i byte, uint32_t first, uint32_t last) {
    (void)first, (void)last;
    return _mm512_i32gather_epi32(byte, p, 1);
}
LEVEL4 ALWAYS_INLINE __m512i texts_picked(const uint8_t *p, __m512i byte, uint32_t first, uint32_t last) {
    if (last - first > 124) return _mm512_i32gather_epi32(byte, p, 1);
    const __m512i same = _mm512_broadcast_i32x4(_mm_setr_epi8(0, 0, 0, 0, 4, 4, 4, 4, 8, 8, 8, 8, 12, 12, 12, 12));
    __m512i at = _mm512_shuffle_epi8(_mm512_sub_epi32(byte, _mm512_set1_epi32((int)first)), same);
    at = _mm512_add_epi8(at, _mm512_set1_epi32(0x03020100));
    return _mm512_permutex2var_epi8(_mm512_loadu_si512(p + first), at, _mm512_loadu_si512(p + first + 64));
}

#define COMPILE_WORDS(NAME, TARGET, TEXTS)                                                                                         \
    TARGET static int64_t NAME(const uint32_t *bits, uint32_t mask, const uint8_t *packed, int64_t base, uint32_t *place, int64_t n) { \
        const __m512i masks = _mm512_set1_epi32((int)mask), three = _mm512_set1_epi32(3), one = _mm512_set1_epi32(1);              \
        const uint32_t more = (uint32_t)(base % 4);                                                                                \
        const uint8_t *p = packed + base / 4;                                                                                      \
        int64_t kept = 0;                                                                                                          \
        for (int64_t i = 0; i < n; i += 16) {                                                                                      \
            int here = n - i < 16 ? (int)(n - i) : 16;                                                                             \
            uint32_t first = (place[i] + more) / 4, last = (place[i + here - 1] + more) / 4;                                       \
            __mmask16 some = (__mmask16)((1u << here) - 1);                                                                        \
            /* those behind the last one are like the first one, but none of `some` */                                             \
            __m512i x = _mm512_mask_loadu_epi32(_mm512_set1_epi32((int)place[i]), some, place + i);                                \
            __m512i at = _mm512_add_epi32(x, _mm512_set1_epi32((int)more)), text = TEXTS(p, _mm512_srli_epi32(at, 2), first, last); \
            /* up to 13 letters behind up to 3 others */                                                                           \
            __m512i w = _mm512_and_si512(_mm512_srlv_epi32(text, _mm512_slli_epi32(_mm512_and_si512(at, three), 1)), masks);       \
            __m512i entry = _mm512_i32gather_epi32(_mm512_srli_epi32(w, 5), bits, 4);                                              \
            some = _mm512_mask_test_epi32_mask(some, entry, _mm512_rolv_epi32(one, w));                                            \
            _mm512_storeu_si512(place + kept, _mm512_maskz_compress_epi32(some, x));                                               \
            kept += __builtin_popcount(some);                                                                                      \
        }                                                                                                                          \
        return kept;                                                                                                               \
    }
COMPILE_WORDS(with_word_avx512, AVX512, texts_gathered)
COMPILE_WORDS(with_word_vbmi, LEVEL4, texts_picked)
#endif

bool anchor_near(const Anchor *a, const uint8_t *packed, int64_t letters, int64_t from, int64_t to) {
    if (from < ANCHOR_MOST_SETS || to > letters) return true;
    for (; from < to; from += 32) {
        uint64_t all = 0x5555555555555555u;
        if (to - from < 32) all &= (1ull << 2 * (to - from)) - 1;
        for (int j = 0; j < a->sets; j++) {
            uint64_t x = genome_letters32(packed, from + a->at[j]);
            all &= fitting((Planes){x, x >> 1}, a->set[j]);
        }
        if (all) return true;
    }
    return false;
}

int64_t anchors_find(const Anchor *a, const uint8_t *packed, int64_t from, int64_t count, int cpu_level, uint32_t *out) {
#if defined(__x86_64__)
    if (cpu_level >= 4 && from) return find_vbmi2(a, packed, from, count, out);
    if (cpu_level >= 3 && from) return find_avx512(a, packed, from, count, out);
    if (cpu_level >= 2) return find_bmi2(a, packed, from, count, out);
#endif
    (void)cpu_level;
    return find_plain(a, packed, from, count, out);
}

int64_t anchors_with_word(const uint32_t *bits, uint32_t mask, const uint8_t *packed, int64_t from, int64_t shift, uint32_t *place, int64_t n,
                          int cpu_level) {
    int64_t base = from + shift;
#if defined(__x86_64__)
    if (cpu_level >= 4 && base >= 0) return with_word_vbmi(bits, mask, packed, base, place, n);
    if (cpu_level >= 3 && base >= 0) return with_word_avx512(bits, mask, packed, base, place, n);
#endif
    (void)cpu_level;
    int64_t first = 0; /* at the start of the genome the first places have no room for a word */
    while (first < n && base + place[first] < 0) first++;
    if (first) memmove(place, place + first, (size_t)(n - first) * sizeof *place);
    return with_word_plain(bits, mask, packed, base, place, n - first);
}
