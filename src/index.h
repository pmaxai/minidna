/* The seed index: where in the genome each word of `letters` letters stands,
 * looking only at positions divisible by `step`.
 *
 *   first[w] .. first[w + 1]   the part of `pos` for the word w (its first
 *                              letter highest, so the words that begin alike
 *                              lie side by side: shorter words work too)
 *   pos[i] * step              the position, rising within a word
 *
 * Words made only of letters like N are left out. The arrays belong to the
 * genome: allocated by index_build, or part of the mapped file. */
#ifndef INDEX_H
#define INDEX_H
#include <stdbool.h>
#include <stdint.h>

enum { INDEX_MIN_LETTERS = 4, INDEX_MAX_LETTERS = 14, INDEX_STEP = 4 };

typedef struct {
    int letters, step; /* step 0: there is no index */
    int64_t count;     /* of positions */
    const uint32_t *first, *pos;
    bool mapped; /* the arrays are part of the file */
} Index;

struct Genome;
bool index_build(struct Genome *g, int threads);
#endif
