/* seeds_list_all makes the same lists on one thread and on several, for queries
 * of different lengths, with and without exact letters. And the quick ways to list the words with no or one error
 * find the same ones as the usual way, each once. */
#define seeds_list own_seeds_list /* the functions of seeds.c that nobody else sees */
#define seeds_list_all own_seeds_list_all
#define seeds_free own_seeds_free
#include "../src/seeds.c"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { PATTERNS = 60, QUERIES = 2 * PATTERNS };

static bool same_list(const Seeds *a, const Seeds *b) { return a->count == b->count && (!a->count || !memcmp(a->s, b->s, (size_t)a->count * sizeof(Seed))); }

static bool test(int64_t k, int64_t exact, Shape shape) {
    static Query q[QUERIES];
    static Cut cut[QUERIES];
    Patterns ps = {0};
    double words = 0;
    for (int i = 0; i < PATTERNS; i++) {
        char p[200];
        int m = i % 3 ? 20 + rand() % 40 : 65 + rand() % 130;
        for (int j = 0; j < m; j++) p[j] = rand() % 30 ? "ACGT"[rand() % 4] : 'N';
        if (!patterns_add(&ps, "p", p, m, true)) return false;
    }
    SeedCosts costs = {.per_word = 50, .per_place = 20, .per_compare = 20, .positions = 1e8 / shape.step};
    for (int i = 0; i < QUERIES; i++) {
        double cost;
        query_make(&q[i], &ps.p[i / 2], i / 2, i % 2);
        query_exact(&q[i], 0, exact);
        if (exact) costs.anchors[0] = costs.anchors[1] = 1e8 / 64;
        cut[i] = seeds_cut(&q[i], k, shape, &costs, 1e12, &cost);
        words += cut[i].words + cut[i].anchor_words;
    }
    Seeds one[3] = {{0}, {0}, {0}}, many[3] = {{0}, {0}, {0}};
    seeds_list_all(&one[0], &one[1], q, cut, 1, QUERIES - 1, k, shape, 1);
    seeds_list_all(&many[0], &many[1], q, cut, 1, QUERIES - 1, k, shape, 4);
    bool right = words > 20000 && one[0].parts == many[0].parts; /* from there on several threads are used */
    for (int l = 0; l < 3; l++) right &= same_list(&one[l], &many[l]);
    for (int64_t i = 0; right && i < one[0].parts; i++) {
        const Section *a = &one[0].section[i], *b = &many[0].section[i];
        const PartInfo *c = &one[0].part[i], *d = &many[0].part[i];
        right &= a->match == b->match && a->from == b->from && a->query == b->query && a->exact == b->exact && a->m == b->m && a->errors == b->errors;
        right &= c->start == d->start && c->exact == d->exact && c->ahead == d->ahead && c->before == d->before && c->after == d->after;
        if (q[a->query].words > 1) right &= one[0].block[i].from == many[0].block[i].from && one[0].block[i].rows.high[2] == many[0].block[i].rows.high[2];
    }
    if (!right) printf("k %lld, %lld exact letters, words of %d: %.0f words, wrong\n", (long long)k, (long long)exact, shape.letters, words);
    for (int l = 0; l < 3; l++) seeds_free(&one[l]), seeds_free(&many[l]);
    for (int i = 0; i < QUERIES; i++) query_free(&q[i]);
    patterns_free(&ps);
    return right;
}

static int by_word(const void *a, const void *b) {
    const Seed *x = a, *y = b;
    return (x->word > y->word) - (x->word < y->word);
}

static bool test_quick_ways(void) {
    Seeds usual = {0}, quick = {0};
    int64_t words = 0;
    bool right = true;
    for (int round = 0; right && round < 60000; round++) {
        char letters[60];
        const int m = 30 + rand() % 30, kinds = 1 + rand() % 4, start = rand() % 10, period = rand() % 3 ? m : 1 + rand() % 5;
        for (int i = 0; i < m; i++) letters[i] = i >= period && rand() % 12 ? letters[i - period] : "ACGT"[rand() % kinds];
        Patterns ps = {0};
        Query q;
        if (!patterns_add(&ps, "p", letters, m, false)) return false;
        query_make(&q, &ps.p[0], 0, rand() % 2);
        const Part p = {.start = start, .len = 3 + rand() % 17, .errors = rand() % 4 > 0, .plain = true};
        const Shape s = {.letters = 2 + rand() % (min64(p.len, 16) - 1), .step = 1};
        const int o = rand() % 2 ? 0 : rand() % (p.len - s.letters + 1);
        const SeedRef ref = {.part = 77, .offset = (uint32_t)o & 63};
        right = p.errors ? one_error_fits(&q, &p, o, s) : one_word_fits(&q, &p, o, s);
        usual.count = quick.count = 0;
        list_offset(&usual, &q, &p, ref, o, s, NULL);
        (p.errors ? list_one_error : list_one_word)(&quick, &q, &p, ref, o, s);
        qsort(usual.s, (size_t)usual.count, sizeof(Seed), by_word);
        qsort(quick.s, (size_t)quick.count, sizeof(Seed), by_word);
        right &= same_list(&usual, &quick);
        words += usual.count;
        if (!right) printf("%.*s, %d errors, part %d + %d, offset %d, words of %d: %lld, %lld\n", m, letters, p.errors, start, p.len, o, s.letters, (long long)usual.count, (long long)quick.count);
        query_free(&q), patterns_free(&ps);
    }
    seeds_free(&usual), seeds_free(&quick);
    return right && words > 1000000;
}

/* The same seeds with and without remembering what follows, for any errors, offsets, open words, exact letters and letters like N. */
static bool test_tails(void) {
    static Tails tails;
    Seeds usual = {0}, quick = {0};
    int64_t words = 0;
    bool right = true;
    for (int round = 0; right && round < 6000; round++) {
        char letters[40];
        const int m = 24 + rand() % 16, period = rand() % 3 ? m : 1 + rand() % 5, others = rand() % 3 ? 0 : 8;
        for (int i = 0; i < m; i++) letters[i] = i >= period && rand() % 12 ? letters[i - period] : others && rand() % others == 0 ? "NRY"[rand() % 3] : "ACGT"[rand() % 4];
        Patterns ps = {0};
        Query q;
        if (!patterns_add(&ps, "p", letters, m, true)) return false;
        query_make(&q, &ps.p[0], 0, rand() % 2);
        if (rand() % 4 == 0) query_exact(&q, rand() % 5, rand() % 5);
        const Part p = {.start = rand() % 8, .len = 6 + rand() % 10, .errors = 1 + rand() % SEED_MAX_ERRORS};
        const Shape s = {.letters = 1 + rand() % (p.errors == 3 ? 9 : 12), .step = 1, .open = rand() % 2};
        const int o = rand() % 5 - (s.letters > 3 ? 3 : 0);
        const SeedRef ref = {.part = 77, .offset = (uint32_t)(o + 3) & 63};
        usual.count = quick.count = 0;
        list_offset(&usual, &q, &p, ref, o, s, NULL);
        list_offset(&quick, &q, &p, ref, o, s, &tails);
        right = same_list(&usual, &quick); /* in the same order, too */
        words += usual.count;
        if (!right) printf("%.*s, %d errors, part %d + %d, offset %d, words of %d: %lld, %lld\n", m, letters, p.errors, p.start, p.len, o, s.letters, (long long)usual.count, (long long)quick.count);
        query_free(&q), patterns_free(&ps);
    }
    seeds_free(&usual), seeds_free(&quick);
    return right && words > 1000000;
}

int main(void) {
    bool right = test(3, 0, (Shape){.letters = 12, .step = 4});
    right &= test(4, 0, (Shape){.letters = 12, .step = 1});
    right &= test(4, 3, (Shape){.letters = 11, .step = 1, .anchored = 10});
    right &= test_quick_ways();
    right &= test_tails();
    return right ? 0 : 1;
}
