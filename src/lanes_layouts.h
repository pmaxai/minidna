/* lanes_template.h for 32, 16 and 8 lanes, and one function for each; TARGET,
 * LEVEL and FOR_LEVEL(x), a name for this kind of processor, are defined. */
#define WORD uint16_t
#define SIGNED int16_t
#define LANES 32
#define NAME(x) FOR_LEVEL(tiny_##x)
#include "lanes_template.h"
#undef WORD
#undef SIGNED
#undef LANES
#undef NAME
#define WORD uint32_t
#define SIGNED int32_t
#define LANES 16
#define NAME(x) FOR_LEVEL(narrow_##x)
#include "lanes_template.h"
#undef WORD
#undef SIGNED
#undef LANES
#undef NAME
#define WORD uint64_t
#define SIGNED int64_t
#define LANES 8
#define NAME(x) FOR_LEVEL(wide_##x)
#include "lanes_template.h"
#undef WORD
#undef SIGNED
#undef LANES
#undef NAME

TARGET static void FOR_LEVEL(lanes32)(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit) {
    (void)state;
    FOR_LEVEL(tiny_short)(q, l, k, hit);
}

TARGET static void FOR_LEVEL(lanes16)(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit) {
    (void)state;
    FOR_LEVEL(narrow_short)(q, l, k, hit);
}

TARGET static void FOR_LEVEL(lanes8)(const Query *q, const Lanes *l, int64_t k, void *state, uint32_t *hit) {
    if (q->words == 1) FOR_LEVEL(wide_short)(q, l, k, hit);
    else FOR_LEVEL(wide_long)(q, l, k, state, hit);
}
#undef TARGET
#undef LEVEL
#undef FOR_LEVEL
