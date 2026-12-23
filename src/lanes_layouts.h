/* lanes_template.h for numbers of 16, 32 and 64 bits; TARGET, LEVEL, VEC and
 * FOR_LEVEL(x), a name for this kind of processor, are defined. The functions:
 * tiny_short, narrow_short, wide_short and wide_long. */
#define WORD uint16_t
#define SIGNED int16_t
#define BITS 16
#define NAME(x) FOR_LEVEL(tiny_##x)
#include "lanes_template.h"
#undef WORD
#undef SIGNED
#undef BITS
#undef NAME
#define WORD uint32_t
#define SIGNED int32_t
#define BITS 32
#define NAME(x) FOR_LEVEL(narrow_##x)
#include "lanes_template.h"
#undef WORD
#undef SIGNED
#undef BITS
#undef NAME
#define WORD uint64_t
#define SIGNED int64_t
#define BITS 64
#define NAME(x) FOR_LEVEL(wide_##x)
#include "lanes_template.h"
#undef WORD
#undef SIGNED
#undef BITS
#undef NAME
#undef TARGET
#undef LEVEL
#undef VEC
#undef FOR_LEVEL
