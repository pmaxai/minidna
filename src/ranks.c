/* See ranks.h. Counting the bits before one is the "rank" of succinct data
 * structures (Jacobson 1989), here with one sum per 64 bits. */
#include "ranks.h"
#include "util.h"
#include "word_filter.h"
#include <string.h>

bool ranks_fit(int64_t n, int letters) {
    /* with few seeds, emptying and adding up the bits would take longer than the lookups */
    return letters <= RANKS_MOST_LETTERS && n >= 1ll << 2 * letters >> 9;
}

static uint64_t bits64(const Ranks *r, uint32_t i) {
    uint64_t x; /* right for little-endian processors, like the packed file */
    memcpy(&x, r->bits + 2 * i, sizeof x);
    return x;
}

static uint32_t rank_of(const Ranks *r, uint32_t w) {
    return r->before[w / 64] + (uint32_t)__builtin_popcountll(bits64(r, w / 64) & ((1ull << w % 64) - 1));
}

Ranks ranks_make(const Seed *s, int64_t n, int letters) {
    int64_t numbers = max64((1ll << 2 * letters) / 64, 1);
    Ranks r = {.mask = word_mask(letters)};
    r.bits = xcalloc((size_t)numbers, sizeof(uint64_t));
    r.before = xmalloc((size_t)numbers * sizeof *r.before);
    r.seed = xcalloc((size_t)n, sizeof *r.seed);
    for (int64_t i = 0; i < n; i++) r.bits[s[i].word / 32] |= 1u << s[i].word % 32;
    uint32_t sum = 0;
    for (int64_t i = 0; i < numbers; i++) r.before[i] = sum, sum += (uint32_t)__builtin_popcountll(bits64(&r, (uint32_t)i));
    for (int64_t i = 0; i < n; i++) {
        Seed *first = &r.seed[rank_of(&r, s[i].word)];
        if (!first->letters) { /* still empty */
            *first = s[i];
            first->next = 0;
        } else {
            r.seed[sum] = s[i];
            r.seed[sum].next = first->next;
            first->next = sum++;
        }
    }
    return r;
}

void ranks_free(Ranks *r) {
    xfree(r->bits);
    xfree(r->before);
    xfree(r->seed);
}

/* As in buckets.c: the seeds are fetched ahead, and nothing branches on how
 * many there are for a word; every round takes one more of those that have some. */
void ranks_look_up(const Ranks *r, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n) {
    uint32_t next[RANKS_MOST_PLACES + 1], at[RANKS_MOST_PLACES + 1];
    int64_t left = 0;
    for (int64_t i = 0; i < n; i++) {
        uint32_t w = (uint32_t)genome_letters29(packed, from + place[i]) & r->mask;
        next[left] = rank_of(r, w), at[left] = place[i];
        __builtin_prefetch(&r->seed[next[left]]);
        left += r->bits[w / 32] >> w % 32 & 1;
    }
    while (left) {
        int64_t rest = 0;
        for (int64_t i = 0; i < left; i++) {
            const Seed *s = &r->seed[next[i]];
            uint32_t p = at[i];
            checker_add(check, s, from + p);
            next[rest] = s->next, at[rest] = p;
            rest += s->next != 0;
        }
        left = rest;
    }
}
