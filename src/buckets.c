/* See buckets.h. */
#include "buckets.h"
#include "util.h"
#include "word_filter.h"

static uint32_t bucket(const Buckets *b, uint32_t text) { return (text & b->mask) * WORD_HASH >> b->shift; }

/* In how many buckets a seed has to stand if these go by `key` letters: shorter
 * words may be followed by anything. */
static int64_t copies(const Seed *s, int key) { return s->ref.letters < key ? 1ll << 2 * (key - s->ref.letters) : 1; }

/* The letters that decide about the bucket. The more, the fewer seeds in one;
 * but there may not be many more copies than seeds. */
static int key_letters(const Seed *s, int64_t n) {
    int64_t with[SEED_MAX_LETTERS + 1] = {0};
    for (int64_t i = 0; i < n; i++) with[s[i].ref.letters]++;
    int key = 1;
    for (; key < SEED_MAX_LETTERS; key++) {
        int64_t all = 0;
        for (int l = 1; l <= SEED_MAX_LETTERS; l++) all += with[l] * copies(&(Seed){.ref.letters = l & 31}, key + 1);
        if (all > n + n / 2) break;
    }
    return key;
}

Buckets buckets_make(const Seed *s, int64_t n, int bits) {
    int key = key_letters(s, n);
    Buckets b = {.mask = word_mask(key), .shift = 32 - bits};
    b.first = xcalloc(((size_t)1 << bits) + 2, sizeof *b.first);
    uint32_t *next = b.first + 2; /* counting sort: next[i] becomes first[i + 1] */
    int64_t all = 0;
    for (int64_t i = 0; i < n; i++)
        for (int64_t c = copies(&s[i], key); c--; all++) next[bucket(&b, s[i].word | (uint32_t)c << 2 * s[i].ref.letters % 32)]++;
    b.seed = xmalloc((size_t)all * sizeof *b.seed);
    for (int64_t i = 1; i < 1ll << bits; i++) next[i] += next[i - 1];
    next = b.first + 1;
    for (int64_t i = 0; i < n; i++)
        for (int64_t c = copies(&s[i], key); c--;) b.seed[next[bucket(&b, s[i].word | (uint32_t)c << 2 * s[i].ref.letters % 32)]++] = s[i];
    return b;
}

void buckets_free(Buckets *b) {
    xfree(b->seed);
    xfree(b->first);
}

/* With many queries the seeds need far more room than the caches have, so
 * everything is fetched ahead. How many seeds a bucket has can't be guessed, so
 * nothing here branches on it: every round looks at one more seed of the
 * buckets that still have some. */
void buckets_look_up(const Buckets *b, Checker *check, const uint8_t *packed, int64_t from, const uint32_t *place, int64_t n) {
    enum { MOST = BUCKETS_MOST_PLACES };
    uint32_t text[MOST + 1], next[MOST + 1], end[MOST + 1], at[MOST + 1], seed[MOST], where[MOST];
    for (int64_t i = 0; i < n; i++) {
        text[i] = (uint32_t)genome_letters29(packed, from + place[i]);
        next[i] = bucket(b, text[i]);
        __builtin_prefetch(&b->first[next[i]]);
    }
    int64_t left = 0;
    for (int64_t i = 0; i < n; i++) {
        uint32_t h = next[i], begin = b->first[h], stop = b->first[h + 1];
        next[left] = begin, end[left] = stop, text[left] = text[i], at[left] = place[i];
        __builtin_prefetch(&b->seed[begin]);
        left += begin < stop;
    }
    while (left) {
        int64_t hits = 0, rest = 0;
        for (int64_t i = 0; i < left; i++) {
            uint32_t s = next[i], w = text[i], p = at[i], e = end[i];
            seed[hits] = s, where[hits] = p;
            hits += !((b->seed[s].word ^ w) << (32 - 2 * b->seed[s].ref.letters));
            next[rest] = s + 1, text[rest] = w, at[rest] = p, end[rest] = e;
            rest += s + 1 < e;
        }
        for (int64_t i = 0; i < hits; i++) checker_add(check, b->seed[seed[i]], from + where[i]);
        left = rest;
    }
}
