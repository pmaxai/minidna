/* See planes.h. */
#include "planes.h"
#include "util.h"
#include <string.h>

#define TARGET
#define LEVEL 0
#define VEC 16
#define NAME(x) x##_plain
#if defined(__x86_64__)
#include <immintrin.h>
#endif
#include "planes_template.h"
typedef struct {
    void (*turn)(const uint8_t *const *lane, void *text);
    void (*find)(const Query *q, int64_t k, const void *text, int64_t from, int64_t to, void *hits, void *memory);
} Planes;
#if defined(__x86_64__)
#undef TARGET
#undef LEVEL
#undef VEC
#undef NAME
#define TARGET __attribute__((target("avx2,bmi2")))
#define LEVEL 2
#define VEC 32
#define NAME(x) x##_avx2
#include "planes_template.h"
#undef TARGET
#undef LEVEL
#undef VEC
#undef NAME
#define TARGET __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,bmi2")))
#define LEVEL 3
#define VEC 64
#define NAME(x) x##_avx512
#include "planes_template.h"
static const Planes *choose(int level) {
    static const Planes all[3] = {{turn_plain, find_plain}, {turn_avx2, find_avx2}, {turn_avx512, find_avx512}};
    return &all[level > 2 ? 2 : level > 1];
}
int planes_bytes(int level) { return level > 2 ? 64 : level > 1 ? 32 : 16; }
#else
static const Planes *choose(int level) {
    static const Planes only = {turn_plain, find_plain};
    return (void)level, &only;
}
int planes_bytes(int level) { return (void)level, 16; }
#endif

int64_t planes_memory(const Query *q, int level) { return (16 * SOME_plain + 2 * q->m) * planes_bytes(level) + q->m * (int64_t)sizeof(void *); }

void planes_find(const Query *q, int64_t k, const void *text, int64_t from, int64_t to, void *hits, void *memory, int level) {
    choose(level)->find(q, k, text, from, to, hits, memory);
}

void planes_turn(const Genome *g, int64_t first, int64_t apart, int64_t columns, void *text, int level) {
    enum { MOST_LANES = 8 * PLANES_MOST_BYTES };
    const int bytes = planes_bytes(level), lanes = 8 * bytes;
    const int64_t unit = planes_unit(level);
    const uint8_t *lane[MOST_LANES];
    uint8_t outside[MOST_LANES][PLANES_MOST_BYTES]; /* for lanes that are partly outside of the genome */
    for (int64_t j = 0; j < columns; j += unit, text = (char *)text + 2 * unit * bytes) {
        for (int i = 0; i < lanes; i++) {
            const int64_t at = first + i * apart + j;
            if (at >= 0 && at + unit <= g->letters) {
                lane[i] = g->packed + at / 4;
                continue;
            }
            /* there any letters do: they can only add hits that are none */
            lane[i] = memset(outside[i], 0, (size_t)bytes);
            const int64_t from = max64(at, 0), to = min64(at + unit, (g->letters + 3) / 4 * 4);
            if (from < to) memcpy(outside[i] + (from - at) / 4, g->packed + from / 4, (size_t)(to - from) / 4);
        }
        choose(level)->turn(lane, text);
    }
}
