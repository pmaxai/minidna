/* See ranks.h. Counting the bits before one is the "rank" of succinct data
 * structures (Jacobson 1989), here with one sum per 64 bits. */
#include "ranks.h"
#include "util.h"
#include "word_filter.h"
#include <string.h>

enum { RANKS_TOGETHER = 256 }; /* places looked up at once: what is fetched ahead for them has to stay in the first cache */

bool ranks_fit(int64_t n, int letters) {
    /* with few seeds, emptying and adding up the bits would take longer than the lookups;
     * the place of a list has 25 bits, and there may be twice as many entries as seeds */
    return letters <= RANKS_MOST_LETTERS && n >= 1ll << 2 * letters >> 9 && n < 1 << 24;
}

static uint64_t bits64(const Ranks *r, uint32_t i) {
    uint64_t x; /* right for little-endian processors, like the packed file */
    memcpy(&x, r->bits + 2 * i, sizeof x);
    return x;
}

static uint32_t rank_of(const Ranks *r, uint32_t w) {
    return r->before[w / 64] + (uint32_t)__builtin_popcountll(bits64(r, w / 64) & ((1ull << w % 64) - 1));
}

static SeedRef list_at(uint32_t i) { return (SeedRef){.part = i & (SEEDS_MOST_PARTS - 1), .offset = i >> 19 & 63, .letters = RANKS_LIST}; }

static uint32_t place_of(SeedRef list) { return list.part | (uint32_t)list.offset << 19; }

/* --- making them ---------------------------------------------------------- */
/* Many seeds are first shared out by the first bits of their words. Then all that belongs to the words of one group fits
 * into the caches, and the groups can be made on several threads: each has the places in `seed` and `lists` that
 * its own seeds have among the sorted ones, which is always enough. The gaps cost nothing. */
enum { MOST_GROUPS = 64, WORTH_GROUPS = 200000 };

typedef struct {
    uint32_t *rank, *next; /* per seed; per word: first how many seeds it has, then where the next one goes */
    int64_t ranks, nexts;  /* room */
} Scratch;

typedef struct {
    Ranks *r;
    const Seed *s;
    Seed *sorted;
    int64_t n, numbers; /* seeds; possible words / 64 */
    int64_t groups, slices;
    int shift; /* of a word to the number of its group */
    int64_t (*at)[MOST_GROUPS]; /* per slice of the seeds: how many are in each group, then where the next one goes */
    int64_t begin[MOST_GROUPS + 1];
    Scratch *scratch; /* one per thread */
} Job;

static void count_slice(void *ctx, int64_t slice, int worker) {
    (void)worker;
    const Job *j = ctx;
    int64_t *at = j->at[slice];
    const Seed *s = j->s + j->n * slice / j->slices, *end = j->s + j->n * (slice + 1) / j->slices;
    for (const int shift = j->shift; s < end; s++) at[s->word >> shift]++;
}

static void share_slice(void *ctx, int64_t slice, int worker) {
    (void)worker;
    const Job *j = ctx;
    int64_t *at = j->at[slice];
    const Seed *s = j->s + j->n * slice / j->slices, *end = j->s + j->n * (slice + 1) / j->slices;
    Seed *sorted = j->sorted;
    for (const int shift = j->shift; s < end; s++) sorted[at[s->word >> shift]++] = *s;
}

static void share_out(Job *j, int threads) {
    j->slices = threads;
    j->at = xcalloc((size_t)j->slices, sizeof *j->at);
    j->sorted = xmalloc((size_t)j->n * sizeof *j->sorted);
    run_tasks(threads, j->slices, count_slice, j);
    int64_t before = 0;
    for (int64_t g = 0; g < j->groups; g++) {
        j->begin[g] = before;
        for (int64_t t = 0; t < j->slices; t++) {
            const int64_t count = j->at[t][g];
            j->at[t][g] = before, before += count;
        }
    }
    run_tasks(threads, j->slices, share_slice, j);
    xfree(j->at);
    j->s = j->sorted;
}

static void make_group(void *ctx, int64_t group, int worker) {
    const Job *j = ctx;
    Ranks *r = j->r;
    Scratch *x = &j->scratch[worker];
    const Seed *s = j->s + j->begin[group];
    const int64_t n = j->begin[group + 1] - j->begin[group];
    const uint32_t base = (uint32_t)j->begin[group];
    uint32_t words = base;
    for (int64_t i = 0; i < n; i++) r->bits[s[i].word / 32] |= 1u << s[i].word % 32;
    for (int64_t i = j->numbers * group / j->groups; i < j->numbers * (group + 1) / j->groups; i++)
        r->before[i] = words, words += (uint32_t)__builtin_popcountll(bits64(r, (uint32_t)i));
    words -= base;
    x->rank = grow(x->rank, &x->ranks, n, sizeof *x->rank);
    x->next = grow(x->next, &x->nexts, words, sizeof *x->next);
    uint32_t *rank = x->rank, *next = x->next;
    if (n) memset(next, 0, words * sizeof *next);
    for (int64_t i = 0; i < n; i++) next[rank[i] = rank_of(r, s[i].word) - base]++;
    /* No branches on whether a word has several seeds. `lists` lies behind `seed`, so one number tells the place in either. */
    const uint32_t lists = (uint32_t)j->n;
    uint32_t listed = base;
    for (uint32_t w = 0; w < words; w++) {
        const uint32_t count = next[w];
        r->seed[base + w] = list_at(listed); /* a single one will take its place */
        next[w] = count > 1 ? lists + listed : base + w;
        listed += count > 1 ? count : 0;
    }
    for (int64_t i = 0; i < n; i++) r->seed[next[rank[i]]++] = s[i].ref;
    for (uint32_t w = 0; w < words; w++) {
        SeedRef *last = &r->seed[next[w] - 1];
        last->letters = next[w] - 1 >= lists ? RANKS_END : last->letters;
    }
}

Ranks ranks_make(Seeds *list, int letters, int threads) {
    const int64_t numbers = max64((1ll << 2 * letters) / 64, 1), n = list->count;
    if (n < RANKS_WORTH) threads = 1;
    Ranks r = {.mask = word_mask(letters), .letters = letters & 31};
    r.bits = xcalloc((size_t)numbers, sizeof(uint64_t));
    r.before = xmalloc((size_t)numbers * sizeof *r.before);
    Job j = {.r = &r, .s = list->s, .n = n, .numbers = numbers, .groups = 1};
    if (n >= (threads > 1 ? RANKS_WORTH : WORTH_GROUPS) && numbers >= MOST_GROUPS) {
        j.groups = MOST_GROUPS, j.shift = 2 * letters - 6;
        share_out(&j, threads);
        /* The list has just the size that is needed, and new memory would take longer than all the rest of this function does for a seed. */
        _Static_assert(sizeof(Seed) == 2 * sizeof(SeedRef), "room for `seed` and `lists`");
        r.seed = (SeedRef *)(void *)list->s;
        list->s = NULL, list->cap = 0;
    } else {
        r.seed = xmalloc((size_t)n * 2 * sizeof *r.seed);
    }
    r.lists = r.seed + n;
    j.begin[j.groups] = n;
    j.scratch = xcalloc((size_t)threads, sizeof *j.scratch);
    run_tasks(threads, j.groups, make_group, &j);
    for (int i = 0; i < threads; i++) xfree(j.scratch[i].rank), xfree(j.scratch[i].next);
    xfree(j.scratch), xfree(j.sorted);
    return r;
}

void ranks_free(Ranks *r) {
    xfree(r->bits);
    xfree(r->before);
    xfree(r->seed);
}

/* --- looking up ----------------------------------------------------------- */
/* The number of places that wait in the checker, held here so that it can stay in a register: read back from memory
 * for every place it would be most of the work. */
static inline void add_if(Checker *c, int *waiting, bool really, SeedRef ref, int64_t pos) {
    if (*waiting == CHECK_BUFFER) c->waiting = CHECK_BUFFER, checker_flush(c), *waiting = 0;
    c->ref[*waiting] = ref, c->pos[*waiting] = pos;
    __builtin_prefetch(&c->seeds->section[ref.part]);
    *waiting += really;
}

/* As in buckets.c: the seeds are fetched ahead, and nothing branches on whether
 * there is one or a list of them, or on how long a list is. */
static void look_up_some(const Ranks *r, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n) {
    uint32_t rank[RANKS_TOGETHER + 1], at[RANKS_TOGETHER + 1];
    int64_t left = 0, lists = 0;
    int waiting = check->waiting;
    for (int64_t i = 0; i < n; i++) {
        uint32_t w = (uint32_t)genome_letters29(packed, from + place[i]) & r->mask;
        rank[left] = rank_of(r, w), at[left] = place[i];
        __builtin_prefetch(&r->seed[rank[left]]);
        left += r->bits[w / 32] >> w % 32 & 1;
    }
    for (int64_t i = 0; i < left; i++) {
        SeedRef s = r->seed[rank[i]];
        uint32_t p = at[i];
        bool list = s.letters == RANKS_LIST;
        add_if(check, &waiting, !list, s, from + p);
        rank[lists] = place_of(s), at[lists] = p; /* now for lists: where they begin */
        lists += list;
        __builtin_prefetch(&r->lists[list ? place_of(s) : 0]);
    }
    while (lists) { /* one more seed of every list that is not at its end */
        int64_t rest = 0;
        for (int64_t i = 0; i < lists; i++) {
            const uint32_t next = rank[i], p = at[i];
            SeedRef s = r->lists[next];
            const bool more = s.letters != RANKS_END;
            s.letters = r->letters;
            add_if(check, &waiting, true, s, from + p);
            rank[rest] = next + 1, at[rest] = p;
            rest += more;
        }
        lists = rest;
    }
    check->waiting = waiting;
}

void ranks_look_up(const Ranks *r, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n) {
    for (int64_t i = 0; i < n; i += RANKS_TOGETHER) look_up_some(r, check, packed, from, place + i, min64(n - i, RANKS_TOGETHER));
}
