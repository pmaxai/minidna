/* The command line. See SPEC.md "Command line". */
#include "genome.h"
#include "pattern.h"
#include "search.h"
#include "util.h"
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

enum { MAX_THREADS = 256 };

static bool number(const char *s, int64_t *out) {
    char *end;
    errno = 0;
    long long v = strtoll(s, &end, 10);
    if (errno || end == s || *end || v < 0) return false;
    *out = v;
    return true;
}

/* Everything one command was given. */
typedef struct {
    Patterns patterns;
    SearchOptions o;
    bool count, iupac, index;
    const char *output;
    const char *plain[4]; /* the arguments that are not options */
    int plains;
} Args;

/* -p and -f have to wait until --iupac is known. */
static bool add_patterns(Args *a, int argc, char **argv) {
    int given = 0;
    for (int i = 0; i < argc; i++) {
        char id[32];
        snprintf(id, sizeof id, "p%d", given + 1);
        if (!strcmp(argv[i], "-p")) {
            const char *letters = argv[++i];
            given++;
            if (!patterns_add(&a->patterns, id, letters, (int64_t)strlen(letters), a->iupac)) return false;
        } else if (!strcmp(argv[i], "-f")) {
            if (!patterns_load(&a->patterns, argv[++i], a->iupac)) return false;
        } else if (!strcmp(argv[i], "-k") || !strcmp(argv[i], "--threads")) {
            i++;
        }
    }
    return true;
}

/* `allowed` lists the options of this command, each with a space around it. */
static bool parse(Args *a, int argc, char **argv, const char *allowed, int plains, const char *usage) {
    a->o.threads = 1;
    for (int i = 0; i < argc; i++) {
        const char *s = argv[i], *v = i + 1 < argc ? argv[i + 1] : NULL;
        char word[32];
        int64_t threads;
        if (s[0] != '-' || !s[1]) {
            if (a->plains == plains) return fail("too many arguments, starting with %s; usage: %s", s, usage);
            a->plain[a->plains++] = s;
            continue;
        }
        if (strlen(s) > sizeof word - 3 || strchr(s, ' ')) return fail("unknown option %s; usage: %s", s, usage);
        snprintf(word, sizeof word, " %s ", s);
        if (!strstr(allowed, word)) return fail("unknown option %s; usage: %s", s, usage);
        bool value = !strcmp(s, "-k") || !strcmp(s, "--threads") || !strcmp(s, "-p") || !strcmp(s, "-f") || !strcmp(s, "-o");
        if (value && !v) return fail("missing value after %s", s);
        i += value;
        if (!strcmp(s, "--all")) a->o.all = true;
        else if (!strcmp(s, "--forward-only")) a->o.forward_only = true;
        else if (!strcmp(s, "--count")) a->count = true;
        else if (!strcmp(s, "--iupac")) a->iupac = true;
        else if (!strcmp(s, "--index")) a->index = true;
        else if (!strcmp(s, "-o")) a->output = v;
        else if (!strcmp(s, "-k") && !number(v, &a->o.k)) return fail("-k needs a number from 0 up, not %s", v);
        else if (!strcmp(s, "--threads")) {
            if (!number(v, &threads) || !threads) return fail("--threads needs a number from 1 up, not %s", v);
            a->o.threads = (int)min64(threads, MAX_THREADS);
        }
    }
    if (a->plains < plains) return fail("something is missing; usage: %s", usage);
    return true;
}

/* --- search --------------------------------------------------------------- */
typedef struct {
    const Genome *g;
    const Patterns *ps;
    int64_t *count; /* per pattern, with --count */
} Printer;

static void count_hits(void *ctx, int64_t pattern, const Hit *h, int64_t n) {
    (void)h;
    ((Printer *)ctx)->count[pattern] += n;
}

static void print_hits(void *ctx, int64_t pattern, const Hit *h, int64_t n) {
    const Printer *p = ctx;
    for (int64_t i = 0; i < n; i++) {
        out_str(p->ps->p[pattern].name);
        out_char('\t');
        out_str(p->g->rec[h[i].record].name);
        out_char('\t');
        out_int(h[i].start);
        out_char('\t');
        out_int(h[i].end);
        out_str(h[i].strand ? "\t-\t" : "\t+\t");
        out_int(h[i].cost);
        out_char('\n');
    }
}

static bool cmd_search(Args *a, int argc, char **argv) {
    if (!parse(a, argc, argv, " -k --all --forward-only --count --threads --iupac -p -f ", 1,
               "minidna search [-k N] [--all] [--forward-only] [--count] [--threads N] (-p LETTERS | -f PATTERNS.fa)... GENOME") ||
        !add_patterns(a, argc, argv))
        return false;
    if (!a->patterns.count) return fail("no patterns given (use -p LETTERS or -f FILE)");
    for (int64_t i = 0; i < a->patterns.count; i++)
        if (a->o.k >= a->patterns.p[i].len)
            return fail("-k must be smaller than the length of every pattern; %s has %lld letters", a->patterns.p[i].name,
                        (long long)a->patterns.p[i].len);
    Genome g;
    if (!genome_open(&g, a->plain[0])) return false;
    trace("opened %lld letters, %lld records", (long long)g.letters, (long long)g.records);
    Printer p = {.g = &g, .ps = &a->patterns};
    if (a->count) p.count = xcalloc((size_t)a->patterns.count, sizeof *p.count);
    a->o.no_starts = a->count;
    bool ok = search(&g, &a->patterns, &a->o, a->count ? count_hits : print_hits, &p);
    for (int64_t i = 0; ok && a->count && i < a->patterns.count; i++) {
        out_str(a->patterns.p[i].name);
        out_char('\t');
        out_int(p.count[i]);
        out_char('\n');
    }
    free(p.count);
    genome_close(&g);
    trace("closed");
    return ok;
}

/* --- the packed file ------------------------------------------------------ */
static bool cmd_pack(Args *a, int argc, char **argv) {
    if (!parse(a, argc, argv, " -o --index ", 1, "minidna pack [--index] GENOME.fa -o FILE.mdna")) return false;
    if (!a->output) return fail("no output file given (use -o FILE.mdna)");
    Genome g;
    if (!genome_open(&g, a->plain[0])) return false;
    trace("read");
    bool ok = !a->index || index_build(&g, (int)min64(max64(sysconf(_SC_NPROCESSORS_ONLN), 1), 16));
    trace("index");
    ok = ok && mdna_write(&g, a->output);
    trace("written");
    genome_close(&g);
    return ok;
}

static bool cmd_info(Args *a, int argc, char **argv) {
    Genome g;
    if (!parse(a, argc, argv, "", 1, "minidna info GENOME") || !genome_open(&g, a->plain[0])) return false;
    for (int64_t i = 0; i < g.records; i++) {
        out_str(g.rec[i].name);
        out_char('\t');
        out_int(g.rec[i].len);
        out_char('\n');
    }
    genome_close(&g);
    return true;
}

static bool extract(const Genome *g, const char *name, const char *from, const char *to) {
    int64_t a, b, r = 0;
    if (!number(from, &a) || !number(to, &b)) return fail("START and END must be numbers from 0 up, not %s %s", from, to);
    while (r < g->records && strcmp(g->rec[r].name, name)) r++;
    if (r == g->records) return fail("there is no record %s (minidna info lists them)", name);
    if (a > b || b > g->rec[r].len)
        return fail("%s has %lld letters, so [%s, %s) is no piece of it", name, (long long)g->rec[r].len, from, to);
    enum { PART = 1 << 14 };
    char text[PART];
    for (int64_t n; a < b; a += n) {
        n = min64(b - a, PART);
        genome_text(g, g->rec[r].start + a, n, text);
        out_bytes(text, (size_t)n);
    }
    out_char('\n');
    return true;
}

static bool cmd_extract(Args *a, int argc, char **argv) {
    Genome g;
    if (!parse(a, argc, argv, "", 4, "minidna extract GENOME RECORD START END") || !genome_open(&g, a->plain[0])) return false;
    bool ok = extract(&g, a->plain[1], a->plain[2], a->plain[3]);
    genome_close(&g);
    return ok;
}

int main(int argc, char **argv) {
    trace("start");
    static const struct {
        const char *name;
        bool (*run)(Args *, int, char **);
    } commands[] = {{"search", cmd_search}, {"pack", cmd_pack}, {"info", cmd_info}, {"extract", cmd_extract}};
    for (size_t i = 0; argc >= 2 && i < sizeof commands / sizeof *commands; i++)
        if (!strcmp(argv[1], commands[i].name)) {
            Args a = {0};
            bool ok = commands[i].run(&a, argc - 2, argv + 2);
            patterns_free(&a.patterns);
            return out_flush() && ok ? 0 : 2;
        }
    fail("%s; the commands are search, pack, info and extract", argc < 2 ? "no command given" : "unknown command");
    return 2;
}
