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

/* A seed that waits because its word has one already. */
typedef struct {
    SeedRef ref;
    uint32_t next; /* number of another one + 1, or 0 */
} More;

/* Every thread makes the parts of the arrays that belong to a range of words. */
typedef struct {
    uint32_t low, high; /* the words / 64 */
    int64_t seeds;
    uint32_t words, first;  /* different ones; how many are in the shares before */
    uint32_t *newest;       /* by rank: the newest waiting seed of a word; NULL if none waits */
    More *more;
    uint32_t listed, first_listed; /* entries of `lists`, those of the shares before */
} Share;

typedef struct {
    Ranks *r;
    const Seed *s;
    int64_t n;
    Share *share;
} Job;

/* Which of the seeds from `at` on belong to a share; without a branch, because that can't be guessed. */
enum { TOGETHER = 256 };
static int belonging(const Job *j, const Share *x, int64_t at, const Seed *out[TOGETHER]) {
    int count = 0;
    for (int64_t i = at; i < min64(at + TOGETHER, j->n); i++) {
        out[count] = &j->s[i];
        count += j->s[i].word / 64 - x->low < x->high - x->low;
    }
    return count;
}

static void mark_words(void *ctx, int64_t task, int worker) {
    (void)worker;
    const Job *j = ctx;
    Share *x = &j->share[task];
    const Seed *mine[TOGETHER];
    for (int64_t at = 0; at < j->n; at += TOGETHER) {
        int count = belonging(j, x, at, mine);
        for (int i = 0; i < count; i++) j->r->bits[mine[i]->word / 32] |= 1u << mine[i]->word % 32;
        x->seeds += count;
    }
    for (uint32_t i = x->low; i < x->high; i++) x->words += (uint32_t)__builtin_popcountll(bits64(j->r, i));
}

/* The first seed of a word goes to its place, all others wait: a chain for every word, newest first. */
static void place_seeds(void *ctx, int64_t task, int worker) {
    (void)worker;
    const Job *j = ctx;
    Share *x = &j->share[task];
    Ranks *r = j->r;
    uint32_t words = x->first, waiting = 0;
    for (uint32_t i = x->low; i < x->high; i++) r->before[i] = words, words += (uint32_t)__builtin_popcountll(bits64(r, i));
    if (x->seeds > x->words) {
        x->newest = xcalloc(x->words, sizeof *x->newest);
        x->more = xmalloc((size_t)(x->seeds - x->words) * sizeof *x->more);
    }
    const Seed *mine[TOGETHER];
    for (int64_t at = 0; at < j->n; at += TOGETHER) {
        uint32_t rank[TOGETHER];
        int count = belonging(j, x, at, mine);
        for (int i = 0; i < count; i++) {
            rank[i] = rank_of(r, mine[i]->word);
            __builtin_prefetch(&r->seed[rank[i]], 1);
        }
        for (int i = 0; i < count; i++) {
            const uint32_t w = rank[i];
            if (!r->seed[w].letters) {
                r->seed[w] = mine[i]->ref;
                continue;
            }
            uint32_t *newest = &x->newest[w - x->first];
            x->listed += *newest ? 1 : 2; /* with the second one the first goes into the list, too */
            x->more[waiting] = (More){mine[i]->ref, *newest}, *newest = ++waiting;
        }
    }
}

static void make_lists(void *ctx, int64_t task, int worker) {
    (void)worker;
    const Job *j = ctx;
    Share *x = &j->share[task];
    Ranks *r = j->r;
    uint32_t listed = x->first_listed;
    for (uint32_t w = 0; x->newest && w < x->words; w++) {
        if (!x->newest[w]) continue;
        SeedRef first = r->seed[x->first + w];
        r->seed[x->first + w] = list_at(listed);
        for (uint32_t i = x->newest[w]; i; i = x->more[i - 1].next) r->lists[listed++] = x->more[i - 1].ref;
        first.letters = RANKS_END;
        r->lists[listed++] = first;
    }
    xfree(x->more);
    xfree(x->newest);
}

Ranks ranks_make(const Seed *s, int64_t n, int letters, int threads) {
    const int64_t numbers = max64((1ll << 2 * letters) / 64, 1), shares = min64(threads, numbers);
    Ranks r = {.mask = word_mask(letters), .letters = letters & 31};
    r.bits = xcalloc((size_t)numbers, sizeof(uint64_t));
    r.before = xmalloc((size_t)numbers * sizeof *r.before);
    Job j = {&r, s, n, xcalloc((size_t)shares, sizeof *j.share)};
    for (int64_t i = 0; i < shares; i++) j.share[i].low = (uint32_t)(numbers * i / shares), j.share[i].high = (uint32_t)(numbers * (i + 1) / shares);
    run_tasks((int)shares, shares, mark_words, &j);
    uint32_t words = 0, listed = 0;
    for (int64_t i = 0; i < shares; i++) j.share[i].first = words, words += j.share[i].words;
    r.seed = xcalloc(words, sizeof *r.seed);
    run_tasks((int)shares, shares, place_seeds, &j);
    for (int64_t i = 0; i < shares; i++) j.share[i].first_listed = listed, listed += j.share[i].listed;
    r.lists = xmalloc((size_t)listed * sizeof *r.lists + 1);
    run_tasks((int)shares, shares, make_lists, &j);
    xfree(j.share);
    return r;
}

void ranks_free(Ranks *r) {
    xfree(r->bits);
    xfree(r->before);
    xfree(r->seed);
    xfree(r->lists);
}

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
