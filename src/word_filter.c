/* See word_filter.h. No arrays on the stack here: gcc 13 aligns them wrongly
 * for AVX-512 in the checking build (GCC bug 110027). All versions read 4 bytes (16 letters) at a byte, and for
 * steps 1 and 2 shift them to get the words between the bytes. */
#include "word_filter.h"
#include "util.h"
#include <math.h>
#include <string.h>

static int64_t filter_plain(const WordFilter *f, int64_t from, int64_t count, uint32_t *out) {
    int64_t n = 0;
    uint32_t mask = word_mask(f->letters);
    const uint8_t *p = f->packed + from / 4;
    int per_byte = f->step < 4 ? 4 / f->step : 1, stride = f->step < 4 ? 1 : f->step / 4;
    for (int64_t i = 0; i < count / per_byte; i++) {
        uint32_t v;
        memcpy(&v, p + i * stride, 4);
        for (int r = 0; r < per_byte; r++) {
            uint32_t product = (v >> (2 * r * f->step) & mask) * WORD_HASH, h = product >> f->shift, bits = f->bits[h / 32];
            out[n] = (uint32_t)(i * stride * 4 + r * f->step);
            n += bits >> (h % 32) & bits >> (product >> (f->shift - 5)) % 32 & 1;
        }
    }
    return n;
}

#if defined(__x86_64__)
#include <immintrin.h>

static inline int at4(const uint8_t *p) {
    int v;
    memcpy(&v, p, 4);
    return v;
}

/* Reads 32-bit numbers `stride` bytes apart: by shuffling up to 4 bytes, else
 * one by one, because gathering is slower on many processors. */
__attribute__((target("avx2,popcnt"), always_inline)) static inline int64_t look_avx2(const WordFilter *f, int64_t from, int64_t count,
                                                                                     uint32_t *out, const bool often) {
    int64_t n = 0;
    const uint8_t *p = f->packed + from / 4;
    int per_byte = f->step < 4 ? 4 / f->step : 1, t = f->step < 4 ? 1 : f->step / 4;
    const __m256i mask = _mm256_set1_epi32((int)word_mask(f->letters)), mul = _mm256_set1_epi32((int)WORD_HASH);
    const __m128i shift = _mm_cvtsi32_si128(f->shift), between = _mm_cvtsi32_si128(2 * f->step), shift_second = _mm_cvtsi32_si128(f->shift - 5);
    const __m256i lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    const __m256i dwords = _mm256_setr_epi32(0, 1, 2, 3, t, t + 1, t + 2, t + 3);
    const __m256i shuffle = _mm256_add_epi32(_mm256_mullo_epi32(_mm256_and_si256(lane, _mm256_set1_epi32(3)),
                                                                _mm256_set1_epi32((t & 7) * 0x01010101)), _mm256_set1_epi32(0x03020100));
    for (int64_t i = 0; i < count / per_byte; i += 8, p += 8 * t) {
        fetch_ahead(p, 8 * t);
        __m256i v;
        if (t <= 4) v = _mm256_shuffle_epi8(_mm256_permutevar8x32_epi32(_mm256_loadu_si256((const __m256i *)p), dwords), shuffle);
        else v = _mm256_setr_epi32(at4(p), at4(p + t), at4(p + 2 * t), at4(p + 3 * t), at4(p + 4 * t), at4(p + 5 * t),
                                   at4(p + 6 * t), at4(p + 7 * t));
        for (int r = 0; r < per_byte; r++, v = _mm256_srl_epi32(v, between)) {
            __m256i product = _mm256_mullo_epi32(_mm256_and_si256(v, mask), mul), h = _mm256_srl_epi32(product, shift);
            __m256i h2 = _mm256_srl_epi32(product, shift_second);
            __m256i w = _mm256_i32gather_epi32((const int *)f->bits, _mm256_srli_epi32(h, 5), 4);
            /* the wanted bits to the top */
            w = _mm256_and_si256(_mm256_sllv_epi32(w, _mm256_andnot_si256(h, _mm256_set1_epi32(31))),
                                 _mm256_sllv_epi32(w, _mm256_andnot_si256(h2, _mm256_set1_epi32(31))));
            unsigned hit = (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(w));
            if (!often && !hit) continue;
            /* one or none, seldom more: so the first is written without looking whether there is any */
            int found = __builtin_popcount(hit);
            out[n] = (uint32_t)((i + __builtin_ctz(hit | 256)) * t * 4 + r * f->step);
            for (int j = 1; j < found; j++) hit &= hit - 1, out[n + j] = (uint32_t)((i + __builtin_ctz(hit)) * t * 4 + r * f->step);
            n += found;
        }
    }
    return n;
}

__attribute__((target("avx2,popcnt"))) static int64_t filter_avx2(const WordFilter *f, int64_t from, int64_t count, uint32_t *out) {
    return f->often ? look_avx2(f, from, count, out, true) : look_avx2(f, from, count, out, false);
}

__attribute__((target("avx512f,avx512bw,avx512dq,avx512vl"))) static int64_t filter_avx512(const WordFilter *f, int64_t from,
                                                                                            int64_t count, uint32_t *out) {
    int64_t n = 0;
    const uint8_t *p = f->packed + from / 4;
    int per_byte = f->step < 4 ? 4 / f->step : 1, t = f->step < 4 ? 1 : f->step / 4;
    const __m512i mask = _mm512_set1_epi32((int)word_mask(f->letters)), mul = _mm512_set1_epi32((int)WORD_HASH);
    const __m128i shift = _mm_cvtsi32_si128(f->shift), between = _mm_cvtsi32_si128(2 * f->step), shift_second = _mm_cvtsi32_si128(f->shift - 5);
    const __m512i lane = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    const __m512i offset = _mm512_mullo_epi32(lane, _mm512_set1_epi32(t)), one = _mm512_set1_epi32(1);
    const __m512i dwords = _mm512_add_epi32(_mm512_and_si512(lane, _mm512_set1_epi32(3)),
                                            _mm512_mullo_epi32(_mm512_srli_epi32(lane, 2), _mm512_set1_epi32(t)));
    const __m512i shuffle = _mm512_add_epi32(_mm512_mullo_epi32(_mm512_and_si512(lane, _mm512_set1_epi32(3)),
                                                                _mm512_set1_epi32((t & 7) * 0x01010101)), _mm512_set1_epi32(0x03020100));
    __m512i at = _mm512_slli_epi32(offset, 2);
    const __m512i next = _mm512_set1_epi32(16 * t * 4), next_shift = _mm512_set1_epi32(f->step);
    for (int64_t i = 0; i < count / per_byte; i += 16, p += 16 * t, at = _mm512_add_epi32(at, next)) {
        fetch_ahead(p, 16 * t);
        __m512i v, pos = at;
        if (t <= 4) v = _mm512_shuffle_epi8(_mm512_permutexvar_epi32(dwords, _mm512_loadu_si512(p)), shuffle);
        else v = _mm512_setr_epi32(at4(p), at4(p + t), at4(p + 2 * t), at4(p + 3 * t), at4(p + 4 * t), at4(p + 5 * t),
                                   at4(p + 6 * t), at4(p + 7 * t), at4(p + 8 * t), at4(p + 9 * t), at4(p + 10 * t), at4(p + 11 * t),
                                   at4(p + 12 * t), at4(p + 13 * t), at4(p + 14 * t), at4(p + 15 * t));
        for (int r = 0; r < per_byte; r++) {
            __m512i product = _mm512_mullo_epi32(_mm512_and_si512(v, mask), mul), h = _mm512_srl_epi32(product, shift);
            __m512i w = _mm512_i32gather_epi32(_mm512_srli_epi32(h, 5), f->bits, 4);
            /* a bit is left over where the entry lacks one of the two: (first | second) & ~w */
            __m512i missing = _mm512_ternarylogic_epi32(_mm512_rolv_epi32(one, h), _mm512_rolv_epi32(one, _mm512_srl_epi32(product, shift_second)),
                                                        w, 0x54);
            __mmask16 hit = _mm512_testn_epi32_mask(missing, missing);
            _mm512_storeu_si512(out + n, _mm512_maskz_compress_epi32(hit, pos));
            n += __builtin_popcount(hit);
            v = _mm512_srl_epi32(v, between);
            pos = _mm512_add_epi32(pos, next_shift);
        }
    }
    return n;
}

enum { GATHERS = 100 };
static const uint32_t some_table[256] = {1};

__attribute__((target("avx2"))) static double gather_time_avx2(void) {
    __m256i at = _mm256_setr_epi32(1, 30, 60, 90, 120, 150, 180, 210), sum = at;
    double begin = now_ms();
    for (int i = 0; i < GATHERS; i++, at = _mm256_add_epi32(at, _mm256_set1_epi32(37)))
        sum = _mm256_xor_si256(sum, _mm256_i32gather_epi32((const int *)some_table, _mm256_and_si256(at, _mm256_set1_epi32(255)), 4));
    __asm__ volatile("" : : "x"(sum)); /* so that the compiler can't leave it out */
    return (now_ms() - begin) * 1e6 / GATHERS;
}

__attribute__((target("avx512f"))) static double gather_time_avx512(void) {
    __m512i at = _mm512_setr_epi32(1, 15, 30, 45, 60, 75, 90, 105, 120, 135, 150, 165, 180, 195, 210, 225), sum = at;
    double begin = now_ms();
    for (int i = 0; i < GATHERS; i++, at = _mm512_add_epi32(at, _mm512_set1_epi32(37)))
        sum = _mm512_xor_si512(sum, _mm512_i32gather_epi32(_mm512_and_si512(at, _mm512_set1_epi32(255)), some_table, 4));
    __asm__ volatile("" : : "v"(sum));
    return (now_ms() - begin) * 1e6 / GATHERS;
}
#endif

double word_filter_delay(int cpu_level) {
#if defined(__x86_64__)
    if (cpu_level < 2) return 0;
    /* nanoseconds for one gather on a Xeon that is not affected, and the numbers it loads */
    const double usual = cpu_level == 2 ? 1.35 : 2.45, each = cpu_level == 2 ? 8 : 16;
    double least = INFINITY;
    for (int i = 0; i < 4; i++) least = fmin(least, cpu_level == 2 ? gather_time_avx2() : gather_time_avx512());
    return fmax(0, least - usual) / each;
#else
    (void)cpu_level;
    return 0;
#endif
}

WordFilterFn word_filter(int cpu_level) {
#if defined(__x86_64__)
    if (cpu_level >= 3) return filter_avx512;
    if (cpu_level >= 2) return filter_avx2;
#endif
    (void)cpu_level;
    return filter_plain;
}
