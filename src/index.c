/* Building the index: a counting sort in two steps, so that the memory being
 * written to stays small. First the positions go into up to 1024 buckets by the
 * first letters of their word, right inside the final array. Then each bucket
 * is sorted by itself, reading the words again from the genome: first by the
 * letters behind the word, then by the word. */
#include "index.h"
#include "genome.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

enum { BUCKET_BITS = 10, AHEAD = 32 };

typedef struct {
    const Genome *g;
    int letters, more, step, parts, buckets, down; /* bucket = word >> down */
    uint32_t *first, *pos;
    int64_t *next;    /* next[part * buckets + bucket]: how many, then where the next one goes */
    int64_t *begin;   /* of each bucket, and the end */
    uint32_t **spare; /* per thread: a copy of a bucket, and twice the words in it */
    bool placing;
} Build;

/* The pieces between long runs of letters like N, whose words would be useless. */
typedef struct {
    int64_t from, to; /* positions of words */
} Piece;

int index_room(int64_t genome_letters, int letters) {
    int more = 0;
    while (more < INDEX_MOST_MORE && letters + more < INDEX_LONGEST && genome_letters / INDEX_STEP < 1ll << (30 - 2 * more)) more++;
    return more;
}

static bool next_piece(const Genome *g, int letters, int more, int64_t *run, Piece *p) {
    if (*run > g->runs) return false;
    p->from = *run ? g->run[*run - 1].start + g->run[*run - 1].len - letters - more + 1 : 0;
    p->to = g->letters;
    while (*run < g->runs && (letters < 8 || g->run[*run].len < 64)) ++*run;
    if (*run < g->runs) p->to = g->run[*run].start;
    ++*run;
    return true;
}

static inline uint32_t word_at(const Build *b, int64_t i, int letters) {
    return genome_word_first_high((uint32_t)genome_letters29(b->g->packed, i * b->step), letters);
}

/* First step, for one part of the genome. */
static void do_part(void *ctx, int64_t part, int worker) {
    (void)worker;
    Build *b = ctx;
    int64_t *next = b->next + part * b->buckets, positions = b->g->letters / b->step + 1;
    int64_t low = positions * part / b->parts, high = positions * (part + 1) / b->parts, run = 0;
    Piece p;
    while (next_piece(b->g, b->letters, b->more, &run, &p)) {
        int64_t i = max64(low, (max64(p.from, 0) + b->step - 1) / b->step), end = min64(high, (p.to + b->step - 1) / b->step);
        if (b->placing)
            for (; i < end; i++) b->pos[next[word_at(b, i, b->letters) >> b->down]++] = (uint32_t)i;
        else
            for (; i < end; i++) next[word_at(b, i, b->letters) >> b->down]++;
    }
}

/* Second step, for one bucket. */
static void do_bucket(void *ctx, int64_t bucket, int worker) {
    Build *b = ctx;
    uint32_t *pos = b->pos + b->begin[bucket], *copy = b->spare[worker], mask = (1u << b->down) - 1;
    int64_t n = b->begin[bucket + 1] - b->begin[bucket];
    uint32_t *found = copy + n, *word = found + n, *first = b->first + (bucket << b->down);
    const uint32_t behind = (1u << 2 * b->more) - 1;
    uint32_t next[(1 << 2 * INDEX_MOST_MORE) + 1] = {0};
    uint32_t *count = xcalloc((size_t)mask + 2, sizeof *count);
    for (int64_t i = 0; i < n; i++) {
        if (i + AHEAD < n) __builtin_prefetch(b->g->packed + (int64_t)pos[i + AHEAD] * b->step / 4);
        found[i] = word_at(b, pos[i], b->letters + b->more);
        next[(found[i] & behind) + 1]++;
        count[(found[i] >> 2 * b->more & mask) + 1]++;
    }
    for (uint32_t l = 0; l < behind; l++) next[l + 1] += next[l];
    for (int64_t i = 0; i < n; i++) {
        uint32_t to = next[found[i] & behind]++;
        copy[to] = pos[i] | (b->more ? (found[i] & behind) << (32 - 2 * b->more) : 0);
        word[to] = found[i] >> 2 * b->more & mask;
    }
    for (int64_t w = 0; w <= mask; w++) {
        count[w + 1] += count[w];
        first[w] = (uint32_t)b->begin[bucket] + count[w];
    }
    for (int64_t i = 0; i < n; i++) pos[count[word[i]]++] = copy[i];
    xfree(count);
}

bool index_build(Genome *g, int threads) {
    Build b = {.g = g, .letters = INDEX_MIN_LETTERS, .step = INDEX_STEP, .parts = threads};
    int64_t positions = g->letters / b.step + 1;
    if (positions >= UINT32_MAX) return fail("the genome is too large for an index (at most 17 billion letters)");
    while (b.letters < INDEX_MAX_LETTERS && 1ll << 2 * (b.letters + 1) <= positions / 4) b.letters++;
    b.more = index_room(g->letters, b.letters);
    int bits = (int)min64(BUCKET_BITS, 2 * b.letters);
    b.buckets = 1 << bits;
    b.down = 2 * b.letters - bits;
    b.next = xcalloc((size_t)b.parts * (size_t)b.buckets, sizeof *b.next);
    b.begin = xcalloc((size_t)b.buckets + 1, sizeof *b.begin);
    run_tasks(threads, b.parts, do_part, &b);
    int64_t count = 0, largest = 0;
    for (int64_t i = 0; i < b.buckets; i++) {
        b.begin[i] = count;
        for (int64_t p = 0; p < b.parts; p++) {
            int64_t n = b.next[p * b.buckets + i];
            b.next[p * b.buckets + i] = count;
            count += n;
        }
        largest = max64(largest, count - b.begin[i]);
    }
    b.begin[b.buckets] = count;
    trace("counted");
    b.pos = xmalloc_large((size_t)count * sizeof *b.pos);
    b.placing = true;
    run_tasks(threads, b.parts, do_part, &b);
    trace("put into %d buckets", b.buckets);
    int64_t words = 1ll << 2 * b.letters;
    b.first = xmalloc_large((size_t)(words + 1) * sizeof *b.first);
    b.first[words] = (uint32_t)count;
    b.spare = xmalloc((size_t)threads * sizeof *b.spare);
    for (int i = 0; i < threads; i++) b.spare[i] = xmalloc((size_t)largest * 3 * sizeof **b.spare);
    run_tasks(threads, b.buckets, do_bucket, &b);
    for (int i = 0; i < threads; i++) xfree(b.spare[i]);
    xfree(b.spare), xfree(b.next), xfree(b.begin);
    g->index = (Index){b.letters, b.step, b.more, count, b.first, b.pos, false};
    return true;
}
