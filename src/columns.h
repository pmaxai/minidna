/* For 32 lanes of 16 bits: 4 vectors from 32 numbers of 64 bits. */
#ifndef COLUMNS_H
#define COLUMNS_H
#if defined(__x86_64__)
#include <immintrin.h>
#include <stdint.h>

/* out[j][i]: the 16 bits j of in[i] */
__attribute__((target("avx512f,avx512bw,avx512dq,avx512vl"), always_inline)) static inline void columns_avx512(const uint64_t *in, __m512i out[4]) {
    const __m512i together = _mm512_broadcast_i32x4(_mm_setr_epi8(0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15));
    const __m512i order = _mm512_setr_epi32(0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15);
    __m512i x[4]; /* 128 bits per column */
    for (int i = 0; i < 4; i++) x[i] = _mm512_permutexvar_epi32(order, _mm512_shuffle_epi8(_mm512_loadu_si512(in + 8 * i), together));
    __m512i low01 = _mm512_shuffle_i64x2(x[0], x[1], 0x44), high01 = _mm512_shuffle_i64x2(x[0], x[1], 0xee);
    __m512i low23 = _mm512_shuffle_i64x2(x[2], x[3], 0x44), high23 = _mm512_shuffle_i64x2(x[2], x[3], 0xee);
    out[0] = _mm512_shuffle_i64x2(low01, low23, 0x88), out[1] = _mm512_shuffle_i64x2(low01, low23, 0xdd);
    out[2] = _mm512_shuffle_i64x2(high01, high23, 0x88), out[3] = _mm512_shuffle_i64x2(high01, high23, 0xdd);
}

/* The same for 16 lanes. */
__attribute__((target("avx2"), always_inline)) static inline void columns_avx2(const uint64_t *in, __m256i out[4]) {
    const __m256i together = _mm256_broadcastsi128_si256(_mm_setr_epi8(0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15));
    const __m256i order = _mm256_setr_epi32(0, 4, 1, 5, 2, 6, 3, 7);
    __m256i x[4]; /* 64 bits per column */
    for (int i = 0; i < 4; i++)
        x[i] = _mm256_permutevar8x32_epi32(_mm256_shuffle_epi8(_mm256_loadu_si256((const __m256i *)(const void *)(in + 4 * i)), together), order);
    __m256i even01 = _mm256_unpacklo_epi64(x[0], x[1]), odd01 = _mm256_unpackhi_epi64(x[0], x[1]);
    __m256i even23 = _mm256_unpacklo_epi64(x[2], x[3]), odd23 = _mm256_unpackhi_epi64(x[2], x[3]);
    out[0] = _mm256_permute2x128_si256(even01, even23, 0x20), out[1] = _mm256_permute2x128_si256(odd01, odd23, 0x20);
    out[2] = _mm256_permute2x128_si256(even01, even23, 0x31), out[3] = _mm256_permute2x128_si256(odd01, odd23, 0x31);
}
#endif
#endif
