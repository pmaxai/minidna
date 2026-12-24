/* seeds_list_all makes the same lists on one thread and on several, for queries
 * of different lengths, with and without exact letters. */
#include "seeds.h"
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

int main(void) {
    bool right = test(3, 0, (Shape){.letters = 12, .step = 4});
    right &= test(4, 0, (Shape){.letters = 12, .step = 1});
    right &= test(4, 3, (Shape){.letters = 11, .step = 1, .anchored = 10});
    return right ? 0 : 1;
}
