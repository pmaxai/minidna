/* Patterns: a name and, per letter, the set of genome letters it matches
 * (bit 0 A, 1 C, 2 G, 3 T). Patterns owns everything; patterns_free frees it. */
#ifndef PATTERN_H
#define PATTERN_H
#include <stdbool.h>
#include <stdint.h>

typedef struct {
    char *name;
    int64_t len;
    uint8_t *set;
} Pattern;

typedef struct {
    Pattern *p;
    int64_t count, cap;
} Patterns;

/* Both check the letters; on failure they print the reason and return false.
 * iupac: also take R Y S W K M B D H V N. */
bool patterns_add(Patterns *ps, const char *name, const char *letters, int64_t n, bool iupac);
bool patterns_load(Patterns *ps, const char *path, bool iupac); /* FASTA */
void patterns_free(Patterns *ps);

/* The set for the complementary letters. */
static inline uint8_t complement_set(uint8_t s) {
    return (uint8_t)((s & 1) << 3 | (s & 2) << 1 | (s & 4) >> 1 | (s & 8) >> 3);
}
#endif
