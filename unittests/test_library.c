/* The public functions of minidna.h, also when memory runs out at every
 * possible place (the address sanitizer then reports what is not freed), when
 * the caller stops, and from several threads at once. */
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../src/minidna.h"
#include "../src/util.h"

static int bad;
#define CHECK(x) ((x) ? (void)0 : (void)(bad = 1, printf("line %d: %s\n", __LINE__, #x)))

typedef struct {
    minidna_hit hit[64];
    int64_t pattern[64];
    int n, most;
} List;

static bool take_many(void *ctx, int64_t pattern, const minidna_hit *h) {
    List *l = ctx;
    if (l->n < 64) l->hit[l->n] = *h, l->pattern[l->n] = pattern;
    return ++l->n != l->most;
}
static bool take(void *ctx, const minidna_hit *h) { return take_many(ctx, 0, h); }

static char error[200];

static void test_simple(void) {
    const char *text = "TTACGTACG\nTTTGACCA";
    minidna *g = minidna_open_letters(text, strlen(text), error, sizeof error);
    CHECK(g && minidna_records(g) == 1 && minidna_record_length(g, 0) == 17 && !*minidna_record_name(g, 0));
    char piece[5] = "";
    CHECK(minidna_letters(g, 0, 7, 11, piece) && !strcmp(piece, "CGTT"));
    CHECK(!minidna_letters(g, 0, 7, 18, piece) && !minidna_letters(g, 1, 0, 0, piece) && !minidna_record_name(g, -1));
    List l = {.most = -1};
    minidna_options o = {.errors = 1};
    CHECK(minidna_search(g, "ACGTACC", -1, &o, take, &l, error, sizeof error) == MINIDNA_OK && l.n == 2);
    CHECK(l.hit[0].start == 2 && l.hit[0].end == 8 && l.hit[0].errors == 1 && l.hit[0].strand == '+' && l.hit[1].strand == '-');
    l = (List){.most = -1};
    CHECK(minidna_search(g, "TGGTCxx", 5, NULL, take, &l, NULL, 0) == MINIDNA_OK && l.n == 1 && l.hit[0].end == 17);
    l = (List){.most = 1};
    CHECK(minidna_search(g, "ACGTACC", -1, &o, take, &l, error, sizeof error) == MINIDNA_STOPPED && l.n == 1);
    CHECK(minidna_search(g, "ACXT", -1, &o, take, &l, error, sizeof error) == MINIDNA_ERROR && strstr(error, "'X'"));
    CHECK(minidna_search(g, "A", -1, &o, take, &l, error, 9) == MINIDNA_ERROR && strlen(error) == 8);
    minidna_close(g);
    CHECK(!minidna_open("/nonexistent", error, sizeof error) && strstr(error, "cannot open"));
    CHECK(!minidna_open_memory("ACGT", 4, NULL, 0));
}

/* a guide with its NGG: errors only in front of it */
static void test_exact(void) {
    const char *text = "TTTACGTTGCACTAGGTTTTACGTAGCACTACGTTTTCCTAGTGCAACGTAA", *guide = "ACGTTGCACTNGG";
    minidna *g = minidna_open_letters(text, strlen(text), error, sizeof error);
    minidna_options o = {.errors = 2, .iupac = true, .exact_end = 3};
    List l = {.most = -1}, again = {.most = -1};
    CHECK(minidna_search(g, guide, -1, &o, take, &l, error, sizeof error) == MINIDNA_OK && l.n == 2);
    CHECK(l.hit[0].start == 3 && l.hit[0].end == 16 && l.hit[0].errors == 0 && l.hit[0].strand == '+');
    CHECK(l.hit[1].start == 37 && l.hit[1].end == 50 && l.hit[1].errors == 0 && l.hit[1].strand == '-');
    minidna_pattern *p = minidna_prepare(guide, -1, &o, error, sizeof error);
    CHECK(p && minidna_search_letters(p, text, strlen(text), take, &again, error, sizeof error) == MINIDNA_OK);
    CHECK(again.n == 2);
    for (int i = 0; i < 2; i++) CHECK(again.hit[i].start == l.hit[i].start && again.hit[i].end == l.hit[i].end && again.hit[i].strand == l.hit[i].strand);
    minidna_pattern_free(p);
    o.exact_start = 8;
    CHECK(minidna_search(g, guide, -1, &o, take, &l, error, sizeof error) == MINIDNA_ERROR && strstr(error, "between"));
    o.exact_start = -1;
    CHECK(!minidna_prepare(guide, -1, &o, error, sizeof error));
    minidna_close(g);
}

/* a genome large enough for the threads and all steps of a search */
enum { LETTERS = 60000 };
static char *fasta;
static size_t fasta_size;
static const char *patterns[3];
static const minidna_options options = {.errors = 3, .threads = 3};

static void make_genome(void) {
    static char p[3][101];
    uint32_t x = 5;
    fasta = malloc(LETTERS + 100);
    fasta_size = (size_t)sprintf(fasta, ">one\n");
    char *s = fasta + fasta_size;
    for (int i = 0; i < LETTERS; i++) s[i] = "ACGT"[(x = x * 1103515245u + 12345u) >> 20 & 3];
    s[LETTERS / 2] = '\n', s[100] = 'N';
    fasta_size += LETTERS;
    for (int i = 0; i < 3; i++) memcpy(p[i], s + 7000 * i + 500, (size_t[]){23, 100, 60}[i]), patterns[i] = p[i];
    p[1][50] = p[1][50] == 'A' ? 'C' : 'A';
}

/* opens and searches; true if everything worked */
static bool whole_run(List *l) {
    minidna *g = minidna_open_memory(fasta, fasta_size, error, sizeof error);
    if (!g) return false;
    minidna_result r = minidna_search_many(g, patterns, 3, &options, take_many, l, error, sizeof error);
    minidna_close(g);
    return r == MINIDNA_OK;
}

static void test_memory(void) {
    List want = {.most = -1};
    CHECK(whole_run(&want) && want.n >= 3);
    long blocks = 0;
    for (;; blocks++) {
        List got = {.most = -1};
        limit_memory(blocks);
        bool ok = whole_run(&got);
        limit_memory(-1);
        if (ok) {
            CHECK(got.n == want.n && !memcmp(got.pattern, want.pattern, sizeof got.pattern));
            break;
        }
        CHECK(!strcmp(error, "out of memory"));
    }
    CHECK(blocks > 20);
}

static minidna *shared;
static void *search_shared(void *ctx) {
    char mine[100];
    for (int i = 0; i < 20; i++) {
        List *l = ctx;
        l->n = 0;
        if (minidna_search_many(shared, patterns, 3, &options, take_many, l, mine, sizeof mine) != MINIDNA_OK) l->n = -1;
    }
    return NULL;
}

static void test_threads(void) {
    shared = minidna_open_memory(fasta, fasta_size, error, sizeof error);
    List l[4] = {{.most = -1}, {.most = -1}, {.most = -1}, {.most = -1}};
    pthread_t id[4];
    for (int i = 0; i < 4; i++) pthread_create(&id[i], NULL, search_shared, &l[i]);
    for (int i = 0; i < 4; i++) pthread_join(id[i], NULL);
    for (int i = 0; i < 4; i++) CHECK(l[i].n == l[0].n && l[i].n >= 3);
    minidna_close(shared);
}

/* a search inside a search */
static bool search_again(void *ctx, const minidna_hit *h) {
    (void)h;
    List l = {.most = 1};
    CHECK(minidna_search(ctx, "ACGTACC", -1, NULL, take, &l, error, sizeof error) == MINIDNA_OK);
    return true;
}

static void test_nested(void) {
    minidna *g = minidna_open_letters("TTACGTACGTTT", 12, error, sizeof error);
    minidna_options o = {.errors = 1};
    CHECK(minidna_search(g, "ACGTACC", -1, &o, search_again, g, error, sizeof error) == MINIDNA_OK);
    minidna_close(g);
}

/* many texts at once give the same hits as one after the other */
static void test_texts(void) {
    enum { TEXTS = 300 };
    const char *text[TEXTS];
    size_t size[TEXTS], at = 200;
    for (int i = 0; i < TEXTS; i++) {
        size[i] = i % 7 ? (size_t)(i * 37 % 90) : 0;
        text[i] = fasta + at;
        at += size[i] % 60; /* they overlap, so there are repeats */
    }
    minidna_options o = {.errors = 2};
    char pattern[] = "ACGTACGTACG";
    memcpy(pattern, fasta + 700, 11);
    List all = {.most = -1};
    minidna *g = minidna_open_texts(text, size, TEXTS, error, sizeof error);
    CHECK(g && minidna_records(g) == TEXTS && !*minidna_record_name(g, 5) && minidna_record_length(g, 6) == (int64_t)size[6]);
    CHECK(minidna_search(g, pattern, -1, &o, take, &all, error, sizeof error) == MINIDNA_OK && all.n >= 1 && all.n < 64);
    minidna_close(g);
    int n = 0;
    for (int i = 0; i < TEXTS; i++) {
        List one = {.most = -1};
        g = minidna_open_letters(text[i], size[i], error, sizeof error);
        CHECK(minidna_search(g, pattern, -1, &o, take, &one, error, sizeof error) == MINIDNA_OK);
        minidna_close(g);
        for (int j = 0; j < one.n; j++, n++) {
            one.hit[j].record = i;
            CHECK(n < all.n && one.hit[j].record == all.hit[n].record && one.hit[j].start == all.hit[n].start &&
                  one.hit[j].end == all.hit[n].end && one.hit[j].errors == all.hit[n].errors && one.hit[j].strand == all.hit[n].strand);
        }
    }
    CHECK(n == all.n);
    const char *const zero_ended[] = {"ACGT", "", "TTACG"};
    g = minidna_open_texts(zero_ended, NULL, 3, error, sizeof error);
    CHECK(g && minidna_record_length(g, 2) == 5 && !minidna_record_length(g, 1));
    minidna_close(g);
    g = minidna_open_texts(NULL, NULL, 0, error, sizeof error);
    all = (List){.most = -1};
    CHECK(g && !minidna_records(g) && minidna_search(g, "ACGT", -1, NULL, take, &all, error, sizeof error) == MINIDNA_OK && !all.n);
    minidna_close(g);
}

static uint32_t seed = 9;
static int below(int n) { return (int)((seed = seed * 1103515245u + 12345u) >> 12) % n; }

enum { TEXT_ROOM = 2048 };
/* a prepared pattern gives the same hits as opening and searching every text */
static void test_prepared(void) {
    static const char *const cpus[] = {"plain", "sse", "avx2", "avx512", "best"};
    static const char strange[] = "NnRacgtu \n\t-*";
    int64_t hits = 0;
    for (int round = 0; round < 6000 && !bad; round++) {
        setenv("MINIDNA_CPU", cpus[round % 5], 1);
        bool wide = round % 4 == 3; /* above 64 letters only sections of the pattern are looked for first */
        int m = wide ? 60 + below(round % 16 == 3 ? 1040 : 260) : 1 + below(64), n = below(round % 11 && !wide ? 300 : 2100), letters = 1 + below(4);
        int each = below(2) ? 15 : 4 + below(60); /* an error among so many letters */
        if (wide && below(3)) letters = 4;
        char pattern[1101] = "", *text = malloc((size_t)n + 1); /* exactly, so that reading further is noticed */
        for (int i = 0; i < m; i++) pattern[i] = "GATC"[below(letters)];
        for (int i = 0; i < n; i++) text[i] = !below(40) && round % 3 ? strange[below(round % 5 ? 8 : 13)] : "GATC"[below(letters)];
        for (int i = 0, at = below(n + 1) - below(9); i < m; i++, at++) {
            if (at >= 0 && at < n && below(each)) text[at] = pattern[i];
            if (!below(each)) at += below(3) - 1;
        }
        minidna_options o = {.errors = below(m < 9 ? m : wide && below(2) ? m / 3 : 9), .all = below(2), .forward_only = below(2)};
        if (below(2)) { /* exact letters, with errors only between them */
            int between = m - (int)o.errors - 1;
            o.exact_start = below(2) ? below(between + 1) % 7 : 0;
            o.exact_end = below(2) ? below(between - (int)o.exact_start + 1) % 9 : 0;
        }
        List want = {.most = below(3) ? -1 : 2}, got = want;
        minidna *g = minidna_open_letters(text, (size_t)n, error, sizeof error);
        minidna_result a = minidna_search(g, pattern, m, &o, take, &want, error, sizeof error);
        minidna_close(g);
        minidna_pattern *p = minidna_prepare(pattern, m, &o, error, sizeof error);
        minidna_result b = minidna_search_letters(p, text, (size_t)n, take, &got, error, sizeof error);
        minidna_pattern_free(p);
        CHECK(p && a == b && want.n == got.n);
        for (int i = 0; i < want.n && i < 64; i++)
            CHECK(want.hit[i].start == got.hit[i].start && want.hit[i].end == got.hit[i].end && want.hit[i].errors == got.hit[i].errors &&
                  want.hit[i].strand == got.hit[i].strand && !got.hit[i].record);
        if (bad) printf("round %d: %s in %d letters, %d errors\n", round, pattern, n, (int)o.errors);
        hits += want.n;
        free(text);
    }
    unsetenv("MINIDNA_CPU");
    CHECK(hits > 4000);
    minidna_options o = {.errors = 4};
    CHECK(!minidna_prepare("ACGT", -1, &o, error, sizeof error) && strstr(error, "more letters"));
    CHECK(!minidna_prepare("ACXT", -1, NULL, error, sizeof error) && strstr(error, "'X'"));
    for (long blocks = 0;; blocks++) {
        limit_memory(blocks);
        minidna_pattern *p = minidna_prepare("ACGTTG", -1, &o, error, sizeof error);
        limit_memory(-1);
        minidna_pattern_free(p);
        if (p) break;
        CHECK(!strcmp(error, "out of memory"));
    }
    minidna_pattern_free(NULL);
}

/* The hardest matches for the quick look at sections: exactly as many errors as allowed, spread evenly, so that
 * no section has fewer than the others, or all behind the first third or half; and mostly of one kind, so that the end is as far off as it can be. */
static void test_spread_errors(void) {
    static const char *const cpus[] = {"plain", "avx2", "best"};
    for (int round = 0; round < 12000 && !bad; round++) {
        setenv("MINIDNA_CPU", cpus[round / 3 % 3], 1);
        int m = 65 + below(round % 5 ? 240 : 960), k = 1 + below(m / (4 + below(20)) + 1), kind = below(4), from = round % 3 ? below(40) : below(300), n = 0, made = 0;
        char pattern[1025], *text = malloc(TEXT_ROOM);
        for (int i = 0; i < m; i++) pattern[i] = "GATC"[below(4)];
        for (; n < from; n++) text[n] = "GATC"[below(4)];
        if (round % 3) k = m / 4, kind = below(2); /* the end is far off, and the text begins close before the match */
        int shift = below(m / k), first = round % 3 ? m / 2 : below(2) ? 0 : m / (2 + below(2)); /* no errors before `first` */
        k = k < (m - first) / 2 ? k : (m - first) / 2;
        for (int i = 0; i < m; i++) {
            bool error = made < k && i >= first && (i - first + shift) * k / (m - first) >= made;
            int what = kind == 3 ? below(3) : kind;
            made += error;
            if (error && what == 0) continue;
            if (error && what == 1) text[n++] = "GATC"[below(4)];
            text[n++] = error && what == 2 ? (pattern[i] == 'A' ? 'C' : 'A') : pattern[i];
        }
        int end = n;
        for (int i = below(300); i > 0; i--) text[n++] = "GATC"[below(4)];
        minidna_options o = {.errors = k, .all = below(2), .forward_only = below(2)};
        List want = {.most = -1}, got = want;
        minidna *g = minidna_open_letters(text, (size_t)n, error, sizeof error);
        CHECK(minidna_search(g, pattern, m, &o, take, &want, error, sizeof error) == MINIDNA_OK && want.n > 0);
        minidna_close(g);
        minidna_pattern *p = minidna_prepare(pattern, m, &o, error, sizeof error);
        CHECK(p && minidna_search_letters(p, text, (size_t)n, take, &got, error, sizeof error) == MINIDNA_OK);
        minidna_pattern_free(p);
        CHECK(want.n == got.n);
        for (int i = 0; i < want.n && i < 64; i++)
            CHECK(want.hit[i].start == got.hit[i].start && want.hit[i].end == got.hit[i].end && want.hit[i].errors == got.hit[i].errors && want.hit[i].strand == got.hit[i].strand);
        if (bad) printf("round %d: %d letters, %d errors of kind %d, ends at %d of %d\n", round, m, k, kind, end, n);
        free(text);
    }
    unsetenv("MINIDNA_CPU");
}

/* So many hits that they are handed on in several rounds while other threads still look for more: the caller stops or memory
 * runs out anywhere among them. Hits come in the caller's own thread and always in the same order. */
typedef struct {
    pthread_t caller;
    int64_t n, most;
    uint64_t sum; /* depends on the order */
    uint64_t at[64]; /* the sum after every 4096 hits */
    bool elsewhere;
} Many;

static bool add_up(void *ctx, int64_t pattern, const minidna_hit *h) {
    Many *m = ctx;
    m->elsewhere |= !pthread_equal(m->caller, pthread_self());
    m->sum = m->sum * 1099511628211u + (uint64_t)(h->end * 64 + h->errors * 32 + pattern) + (uint64_t)h->start * 7919 + (uint64_t)h->strand;
    if (++m->n % 4096 == 0 && m->n / 4096 < 64) m->at[m->n / 4096] = m->sum;
    return m->n != m->most;
}

static void test_many_hits(void) {
    enum { MANY = 1200000, COUNT = 24, LONG = 12 };
    static char letters[COUNT][LONG + 1];
    const char *p[COUNT];
    char *text = malloc(MANY);
    uint32_t x = 77;
    for (int i = 0; i < MANY; i++) text[i] = "ACGT"[(x = x * 1103515245u + 12345u) >> 20 & 3];
    for (int i = 0; i < COUNT; i++) p[i] = memcpy(letters[i], text + 1000 * i, LONG);
    minidna *g = minidna_open_letters(text, MANY, error, sizeof error);
    minidna_options o = {.errors = 3, .all = true, .threads = 1};
    Many want = {.caller = pthread_self(), .most = -1};
    CHECK(g && minidna_search_many(g, p, COUNT, &o, add_up, &want, error, sizeof error) == MINIDNA_OK && want.n > 60000);
    for (int i = 0; i < 24; i++) {
        Many got = {.caller = pthread_self(), .most = i % 3 ? 1 + (int64_t)((x = x * 1103515245u + 12345u) % (uint64_t)want.n) : -1};
        o.threads = 1 + i % 4;
        if (i % 6 == 5) limit_memory(200 + (x >> 8) % 300);
        const minidna_result r = minidna_search_many(g, p, COUNT, &o, add_up, &got, error, sizeof error);
        limit_memory(-1);
        CHECK(!got.elsewhere && (i % 3 || (r == MINIDNA_OK && got.n == want.n && got.sum == want.sum)));
        CHECK(i % 3 == 0 || r == (got.n == got.most ? MINIDNA_STOPPED : MINIDNA_ERROR));
        for (int64_t j = 1; j <= got.n / 4096 && j < 64; j++) CHECK(got.at[j] == want.at[j]);
    }
    minidna_close(g);
    free(text);
}

int main(void) {
    test_prepared();
    test_spread_errors();
    make_genome();
    test_texts();
    test_simple();
    test_exact();
    test_memory();
    test_threads();
    test_nested();
    test_many_hits();
    free(fasta);
    return bad;
}
