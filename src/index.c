/* Building the index: counting sort. Each thread takes a range of words and
 * reads the whole genome for it, so no thread needs a table of its own. */
#include "index.h"
#include "genome.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

typedef struct {
    const Genome *g;
    int letters, step, parts;
    uint32_t *first, *pos;
    bool placing; /* second pass */
} Build;

/* The pieces between long runs of letters like N, whose words would be useless. */
typedef struct {
    int64_t from, to; /* positions of words */
} Piece;

static bool next_piece(const Genome *g, int letters, int64_t *run, Piece *p) {
    if (*run > g->runs) return false;
    p->from = *run ? g->run[*run - 1].start + g->run[*run - 1].len - letters + 1 : 0;
    p->to = g->letters;
    while (*run < g->runs && (letters < 8 || g->run[*run].len < 64)) ++*run;
    if (*run < g->runs) p->to = g->run[*run].start;
    ++*run;
    return true;
}

static void do_words(void *ctx, int64_t part, int worker) {
    (void)worker;
    Build *b = ctx;
    int64_t words = 1ll << 2 * b->letters;
    uint32_t low = (uint32_t)(words * part / b->parts), high = (uint32_t)(words * (part + 1) / b->parts - 1);
    int64_t run = 0;
    Piece p;
    while (next_piece(b->g, b->letters, &run, &p))
        for (int64_t i = (max64(p.from, 0) + b->step - 1) / b->step * b->step; i < p.to; i += b->step) {
            uint32_t w = genome_word_first_high((uint32_t)genome_letters32(b->g->packed, i), b->letters);
            if (w - low > high - low) continue;
            if (b->placing) b->pos[b->first[w + 1]++] = (uint32_t)(i / b->step);
            else b->first[w + 2]++;
        }
}

bool index_build(Genome *g, int threads) {
    Build b = {.g = g, .letters = INDEX_MIN_LETTERS, .step = INDEX_STEP, .parts = threads};
    int64_t positions = g->letters / b.step + 1;
    if (positions >= UINT32_MAX) return fail("the genome is too large for an index (at most 17 billion letters)");
    while (b.letters < INDEX_MAX_LETTERS && 1ll << 2 * (b.letters + 1) <= positions / 4) b.letters++;
    int64_t words = 1ll << 2 * b.letters;
    b.first = xcalloc((size_t)words + 2, sizeof *b.first);
    run_tasks(threads, b.parts, do_words, &b); /* counts the word w in first[w + 2] */
    for (int64_t w = 2; w <= words + 1; w++) b.first[w] += b.first[w - 1];
    /* first[w + 1] is now where w begins; placing moves it to where w ends */
    int64_t count = b.first[words + 1];
    b.pos = xmalloc((size_t)count * sizeof *b.pos);
    b.placing = true;
    run_tasks(threads, b.parts, do_words, &b);
    g->index = (Index){b.letters, b.step, count, b.first, b.pos, false};
    return true;
}
