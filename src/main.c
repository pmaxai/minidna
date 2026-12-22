/* The command line. See SPEC.md "Command line". */
#include "genome.h"
#include "search.h"
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail(const char *what, const char *arg) {
    fprintf(stderr, "error: %s%s%s\n", what, arg ? ": " : "", arg ? arg : "");
    return 2;
}

static bool number(const char *s, int64_t *out) {
    char *end;
    errno = 0;
    long long v = strtoll(s, &end, 10);
    if (errno || end == s || *end || v < 0) return false;
    *out = v;
    return true;
}

typedef struct {
    int64_t k;
    bool all, forward_only, count;
} Options;

static bool check_patterns(const Genome *p, int64_t k) {
    if (!p->count) return fail("no patterns given (use -p LETTERS or -f FILE)", NULL), false;
    for (int64_t i = 0; i < p->count; i++) {
        const Record *r = &p->rec[i];
        if (!r->len) return fail("empty pattern", r->id), false;
        if (k >= r->len) return fail("-k must be smaller than the pattern's length", r->id), false;
        for (int64_t j = 0; j < r->len; j++)
            if (r->code[j] > 3) return fail("a pattern may only hold A, C, G, T and U", r->id), false;
    }
    return true;
}

static void print_hits(const char *pat, const char *rec, const Hits *fwd, const Hits *rev) {
    int64_t a = 0, b = 0;
    while (a < fwd->count || b < rev->count) {
        bool f = b >= rev->count || (a < fwd->count && fwd->hit[a].end <= rev->hit[b].end);
        const Hit *h = f ? &fwd->hit[a++] : &rev->hit[b++];
        printf("%s\t%s\t%lld\t%lld\t%c\t%lld\n", pat, rec, (long long)h->start, (long long)h->end, f ? '+' : '-',
               (long long)h->cost);
    }
}

static void search_pattern(const Record *p, const Genome *g, const Options *o) {
    uint8_t *rc = malloc((size_t)p->len);
    if (!rc) exit(3);
    for (int64_t i = 0; i < p->len; i++) rc[i] = (uint8_t)(3 - p->code[p->len - 1 - i]);
    int64_t total = 0;
    Hits fwd = {0}, rev = {0};
    for (int64_t r = 0; r < g->count; r++) {
        const Record *t = &g->rec[r];
        fwd.count = rev.count = 0;
        search_text(p->code, p->len, t->code, t->len, o->k, o->all, &fwd);
        if (!o->forward_only) search_text(rc, p->len, t->code, t->len, o->k, o->all, &rev);
        total += fwd.count + rev.count;
        if (!o->count) print_hits(p->id, t->id, &fwd, &rev);
    }
    if (o->count) printf("%s\t%lld\n", p->id, (long long)total);
    free(fwd.hit);
    free(rev.hit);
    free(rc);
}

static int cmd_search(int argc, char **argv) {
    Options o = {0};
    Genome pats = {0}, g = {0};
    const char *path = NULL;
    int status = 2, given = 0;
    for (int i = 0; i < argc; i++) {
        const char *a = argv[i], *v = i + 1 < argc ? argv[i + 1] : NULL;
        int64_t threads;
        if (!strcmp(a, "--all")) o.all = true;
        else if (!strcmp(a, "--forward-only")) o.forward_only = true;
        else if (!strcmp(a, "--count")) o.count = true;
        else if (!strcmp(a, "-k") || !strcmp(a, "--threads") || !strcmp(a, "-p") || !strcmp(a, "-f")) {
            if (!v) { fail("missing value after", a); goto end; }
            i++;
            if (!strcmp(a, "-k")) {
                if (!number(v, &o.k)) { fail("-k needs a number from 0 up, not", v); goto end; }
            } else if (!strcmp(a, "--threads")) { /* accepted; this version uses one */
                if (!number(v, &threads) || !threads) { fail("--threads needs a number from 1 up, not", v); goto end; }
            } else if (!strcmp(a, "-p")) {
                char id[32];
                snprintf(id, sizeof id, "p%d", ++given);
                genome_add(&pats, id, v);
            } else if (!genome_load(&pats, v, true)) goto end;
        } else if (a[0] == '-') { fail("unknown option", a); goto end; }
        else if (path) { fail("more than one genome file", a); goto end; }
        else path = a;
    }
    if (!path) { fail("no genome file given", NULL); goto end; }
    if (!check_patterns(&pats, o.k) || !genome_load(&g, path, false)) goto end;
    for (int64_t i = 0; i < pats.count; i++) search_pattern(&pats.rec[i], &g, &o);
    status = fflush(stdout) || ferror(stdout) ? 1 : 0;
end:
    genome_free(&pats);
    genome_free(&g);
    return status;
}

int main(int argc, char **argv) {
    if (argc >= 2 && !strcmp(argv[1], "search")) return cmd_search(argc - 2, argv + 2);
    fputs("usage: minidna search [-k ERRORS] [--all] [--forward-only] [--count] [--threads N]\n"
          "                      (-p LETTERS | -f PATTERNS.fa)... GENOME.fa\n", stderr);
    return 2;
}
