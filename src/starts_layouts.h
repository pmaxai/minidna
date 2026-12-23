/* starts_template.h for every kind of processor, with the numbers of one size:
 * CELL (their type), CELL_BYTES, CELLS(x) and CELLS_MASK(x) (the names of
 * instructions for them), SIZED(x) (names of functions) and WIDEST (diagonals)
 * are defined. */
#if CELL_BYTES == 2 /* SSSE3 has no minimum of 32-bit numbers */
#define TARGET __attribute__((target("ssse3")))
#define VEC __m128i
#define LANES (16 / CELL_BYTES)
#define NAME(x) SIZED(x##_sse)
#define LOAD(p) _mm_loadu_si128((const __m128i *)(const void *)(p))
#define STORE(p, v) _mm_storeu_si128((__m128i *)(void *)(p), v)
#define ALL(x) CELLS(_mm_set1_epi)(x)
#define ADD(a, b) CELLS(_mm_add_epi)(a, b)
#define MIN(a, b) CELLS(_mm_min_epi)(a, b)
#define NONE(a, b, x) _mm_and_si128(CELLS(_mm_cmpeq_epi)(_mm_and_si128(a, b), _mm_setzero_si128()), x)
#define UP(before, v) _mm_alignr_epi8(v, before, 16 - CELL_BYTES)
#define DOWN(v, behind) _mm_alignr_epi8(behind, v, CELL_BYTES)
#include "starts_template.h"
#undef TARGET
#undef VEC
#undef LANES
#undef NAME
#undef LOAD
#undef STORE
#undef ALL
#undef ADD
#undef MIN
#undef NONE
#undef UP
#undef DOWN
#endif

#define TARGET __attribute__((target("avx2")))
#define VEC __m256i
#define LANES (32 / CELL_BYTES)
#define NAME(x) SIZED(x##_avx2)
#define LOAD(p) _mm256_loadu_si256((const __m256i *)(const void *)(p))
#define STORE(p, v) _mm256_storeu_si256((__m256i *)(void *)(p), v)
#define ALL(x) CELLS(_mm256_set1_epi)(x)
#define ADD(a, b) CELLS(_mm256_add_epi)(a, b)
#define MIN(a, b) CELLS(_mm256_min_epi)(a, b)
#define NONE(a, b, x) _mm256_and_si256(CELLS(_mm256_cmpeq_epi)(_mm256_and_si256(a, b), _mm256_setzero_si256()), x)
#define UP(before, v) _mm256_alignr_epi8(v, _mm256_permute2x128_si256(before, v, 0x21), 16 - CELL_BYTES)
#define DOWN(v, behind) _mm256_alignr_epi8(_mm256_permute2x128_si256(v, behind, 0x21), v, CELL_BYTES)
#include "starts_template.h"
#undef TARGET
#undef VEC
#undef LANES
#undef NAME
#undef LOAD
#undef STORE
#undef ALL
#undef ADD
#undef MIN
#undef NONE
#undef UP
#undef DOWN

#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl")))
#define VEC __m512i
#define LANES (64 / CELL_BYTES)
#define NAME(x) SIZED(x##_avx512)
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p, v) _mm512_storeu_si512(p, v)
#define ALL(x) CELLS(_mm512_set1_epi)(x)
#define ADD(a, b) CELLS(_mm512_add_epi)(a, b)
#define MIN(a, b) CELLS(_mm512_min_epi)(a, b)
#define NONE(a, b, x) CELLS(_mm512_maskz_mov_epi)(CELLS_MASK(_mm512_testn_epi)(a, b), x)
#define UP(before, v) _mm512_alignr_epi8(v, _mm512_alignr_epi64(v, before, 6), 16 - CELL_BYTES)
#define DOWN(v, behind) _mm512_alignr_epi8(_mm512_alignr_epi64(behind, v, 2), v, CELL_BYTES)
#include "starts_template.h"
#undef TARGET
#undef VEC
#undef LANES
#undef NAME
#undef LOAD
#undef STORE
#undef ALL
#undef ADD
#undef MIN
#undef NONE
#undef UP
#undef DOWN
#undef CELL
#undef CELL_BYTES
#undef CELLS
#undef CELLS_MASK
#undef SIZED
#undef WIDEST
