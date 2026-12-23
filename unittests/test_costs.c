/* costs.c against query_costs, which does one piece of text at a time. The
 * quick test for long queries may never say "hopeless" where there is a hit,
 * and should say so for most unrelated texts. */
#include "costs.h"
#include "util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t state = 11;
static int below(int n) {
    state = state * 6364136223846793005u + 1442695040888963407u;
    return (int)((state >> 33) % (uint64_t)n);
}

/* m letters, and a text that has them with a few errors, or not at all */
static void make(int m, int n, int rate, char *pattern, char *text) {
    int letters = 2 + below(3);
    for (int i = 0; i < m; i++) pattern[i] = "ACGT"[below(letters)];
    for (int i = 0; i < n; i++) text[i] = below(70) ? "ACGT"[below(letters)] : 'N';
    for (int i = 0, at = below(n + 1) - below(m + 1) / 2; rate && i < m; i++, at++) {
        if (at >= 0 && at < n && below(100) >= rate) text[at] = pattern[i];
        if (below(200) < rate) at += below(3) - 1;
    }
}

static bool open_text(Genome *g, const char *text, int n) {
    size_t size = (size_t)n;
    return texts_parse(g, &text, &size, 1);
}

static bool together(int round, int level) {
    CostTask t[COSTS_LANES];
    Query q[COSTS_LANES];
    int tasks = 1 + below(COSTS_LANES), words = 2 + below(COSTS_MOST_WORDS - 1), k = below(60);
    for (int i = 0; i < tasks; i++) {
        int m = words * 64 - below(64), n = 1 + below(i % 2 ? COSTS_MOST_LETTERS : 2 * m);
        char pattern[300], text[COSTS_MOST_LETTERS];
        uint8_t *code = malloc((size_t)n);
        make(m, n, below(2) * (1 + below(20)), pattern, text);
        for (int j = 0; j < n; j++) code[j] = (uint8_t)(strchr("ACGTN", text[j]) - "ACGTN");
        Patterns ps = {0};
        if (!patterns_add(&ps, "p", pattern, m, false)) return false;
        query_make(&q[i], &ps.p[0], 0, below(2));
        patterns_free(&ps);
        t[i] = (CostTask){&q[i], code, n, malloc((size_t)n * sizeof(int32_t)), false};
    }
    costs_find(t, tasks, k, level);
    bool ok = true;
    for (int i = 0; i < tasks; i++) {
        int32_t *want = malloc((size_t)t[i].n * sizeof *want);
        query_costs(&q[i], t[i].text, t[i].n, k, want);
        bool any = false;
        for (int64_t j = 0; j < t[i].n; j++) any |= want[j] <= k;
        ok &= any == t[i].any;
        for (int64_t j = 0; any && j < t[i].n; j++) ok &= want[j] <= k ? t[i].cost[j] == want[j] : t[i].cost[j] > k;
        if (!ok) printf("round %d, level %d: task %d of %d, %lld letters in %lld, %d errors\n", round, level, i, tasks, (long long)q[i].m, (long long)t[i].n, k);
        free(want), free(t[i].cost), free((void *)(uintptr_t)t[i].text);
        query_free(&q[i]);
        if (!ok) return false;
    }
    return true;
}

static int hopeless, unrelated;
static bool alone(int round, int level) {
    int m = 257 + below(1200), k = below(m / 8), n = m - k + below(4 * k + 4), whole = n + below(300), from = below(whole - n + 1), rate = below(3) * below(12);
    char *pattern = malloc((size_t)m), *text = malloc((size_t)whole);
    make(m, whole, rate, pattern, text);
    Patterns ps = {0};
    Genome g = {0};
    Query q;
    if (!patterns_add(&ps, "p", pattern, m, false) || !open_text(&g, text, whole)) return false;
    query_make(&q, &ps.p[0], 0, 0);
    uint8_t *code = malloc((size_t)n);
    int32_t *cost = malloc((size_t)n * sizeof *cost);
    genome_codes(&g, from, n, code);
    query_costs(&q, code, n, k, cost);
    bool any = false, none = costs_hopeless(&q, &g, from, n, k, level);
    for (int j = 0; j < n; j++) any |= cost[j] <= k;
    if (!rate && level > 1) unrelated++, hopeless += none;
    if (any && none) printf("round %d, level %d: hit lost, %d letters, %d errors, text %d..%d of %d\n", round, level, m, k, from, from + n, whole);
    query_free(&q), patterns_free(&ps), genome_close(&g);
    free(pattern), free(text), free(code), free(cost);
    return !(any && none);
}

int main(void) {
    int best = cpu_level();
    for (int round = 0; round < 3000; round++) {
        if (best > 1 && !together(round, 2 + below(best - 1))) return 1;
        if (!alone(round, below(best + 1))) return 1;
    }
    printf("hopeless: %d of %d unrelated texts\n", hopeless, unrelated);
    return best > 1 && hopeless * 2 < unrelated;
}
