/* The seed index: where in the genome each word of `letters` letters stands,
 * looking only at positions divisible by `step`.
 *
 *   first[w] .. first[w + 1]   the part of `pos` for the word w (its first
 *                              letter highest, so the words that begin alike
 *                              lie side by side: shorter words work too)
 *   index_number(x, i) * step  the position
 *
 * The number of a position leaves some of the 32 bits free, and these hold the
 * next `more` letters behind the word, the first one highest. The positions of
 * a word are sorted by them, so it can be looked up with up to `more` further
 * letters, too. Positions with the same letters are rising.
 *
 * Words made only of letters like N are left out. The arrays belong to the
 * genome: allocated by index_build, or part of the mapped file. */
#ifndef INDEX_H
#define INDEX_H
#include <stdbool.h>
#include <stdint.h>

enum { INDEX_MIN_LETTERS = 4, INDEX_MAX_LETTERS = 14, INDEX_STEP = 4, INDEX_MOST_MORE = 5, INDEX_LONGEST = 16 /* word and letters behind it */ };

typedef struct {
    int letters, step; /* step 0: there is no index */
    int more;          /* letters behind the word, in the highest bits of `pos` */
    int64_t count;     /* of positions */
    const uint32_t *first, *pos;
    bool mapped; /* the arrays are part of the file */
} Index;

/* The number of a position without the letters behind its word. */
static inline uint32_t index_number(const Index *x, uint32_t i) { return x->pos[i] & UINT32_MAX >> 2 * x->more; }

/* How many letters fit next to the numbers of the positions in so many letters of genome. */
int index_room(int64_t genome_letters, int letters);

struct Genome;
bool index_build(struct Genome *g, int threads);
#endif
