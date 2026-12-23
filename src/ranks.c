/* See ranks.h. Counting the bits before one is the "rank" of succinct data
 * structures (Jacobson 1989), here with one sum per 64 bits. */
#include "ranks.h"
#include "util.h"
#include "word_filter.h"
#include <string.h>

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

Ranks ranks_make(const Seed *s, int64_t n, int letters) {
    int64_t numbers = max64((1ll << 2 * letters) / 64, 1);
    Ranks r = {.mask = word_mask(letters), .letters = letters & 31};
    r.bits = xcalloc((size_t)numbers, sizeof(uint64_t));
    r.before = xmalloc((size_t)numbers * sizeof *r.before);
    for (int64_t i = 0; i < n; i++) r.bits[s[i].word / 32] |= 1u << s[i].word % 32;
    uint32_t words = 0;
    for (int64_t i = 0; i < numbers; i++) r.before[i] = words, words += (uint32_t)__builtin_popcountll(bits64(&r, (uint32_t)i));
    r.seed = xcalloc(words, sizeof *r.seed);
    /* The first seed of a word goes to its place, all others wait: a chain for every word, newest first. */
    typedef struct {
        SeedRef ref;
        uint32_t next; /* number of another one + 1, or 0 */
    } More;
    More *more = xmalloc((size_t)(n - words) * sizeof *more + 1);
    uint32_t *newest = NULL; /* by rank, only if needed */
    uint32_t waiting = 0, listed = 0;
    if (n > words) newest = xcalloc(words, sizeof *newest);
    for (int64_t i = 0; i < n; i++) {
        uint32_t w = rank_of(&r, s[i].word);
        if (!r.seed[w].letters) r.seed[w] = s[i].ref;
        else more[waiting] = (More){s[i].ref, newest[w]}, newest[w] = ++waiting;
    }
    r.lists = xmalloc((size_t)waiting * 2 * sizeof *r.lists + 1); /* with every second one at least one more: the first */
    for (uint32_t w = 0; waiting && w < words; w++) {
        if (!newest[w]) continue;
        SeedRef first = r.seed[w];
        r.seed[w] = list_at(listed);
        for (uint32_t j = newest[w]; j; j = more[j - 1].next) r.lists[listed++] = more[j - 1].ref;
        first.letters = RANKS_END;
        r.lists[listed++] = first;
    }
    xfree(more);
    xfree(newest);
    return r;
}

void ranks_free(Ranks *r) {
    xfree(r->bits);
    xfree(r->before);
    xfree(r->seed);
    xfree(r->lists);
}

/* As in buckets.c: the seeds are fetched ahead, and nothing branches on whether
 * there is one or a list of them. */
void ranks_look_up(const Ranks *r, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n) {
    uint32_t rank[RANKS_MOST_PLACES + 1], at[RANKS_MOST_PLACES + 1];
    int64_t left = 0, lists = 0;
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
        checker_add_if(check, !list, (Seed){0, s}, from + p);
        rank[lists] = place_of(s), at[lists] = p; /* now for lists: where they begin */
        lists += list;
    }
    for (int64_t i = 0; i < lists; i++) {
        const SeedRef *s = &r->lists[rank[i]];
        bool more;
        do {
            Seed now = {0, *s++};
            more = now.ref.letters != RANKS_END;
            now.ref.letters = r->letters;
            checker_add(check, now, from + at[i]);
        } while (more);
    }
}
