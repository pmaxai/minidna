/* See shell.h and SPEC.md "Stages". */
#include "shell.h"
#include "output.h"
#include "print.h"
#include "util.h"
#include <ctype.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Splits a line into its words; returns how many there are, up to 3. */
static int split(char *line, char *word[3]) {
    int n = 0;
    for (char *c = line; *c && n < 3;) {
        while (isspace((unsigned char)*c)) c++;
        if (!*c) break;
        word[n++] = c;
        while (*c && !isspace((unsigned char)*c)) c++;
        if (*c) *c++ = 0;
    }
    return n;
}

typedef struct {
    const Genome *g;
    const char *letters, *errors; /* the words of the line */
    int threads;
    bool terminal, ok;
    int64_t number;
    double ms; /* how long the search took */
} Question;

/* One search; q->ok is false after a mistake in the line. */
static void answer(void *ctx) {
    Question *q = ctx;
    SearchOptions o = {.threads = q->threads};
    if (q->errors && !parse_number(q->errors, &o.k)) {
        q->ok = fail("the number of errors must be 0 or more, not %s", q->errors);
        return;
    }
    Patterns ps = {0};
    char name[32];
    snprintf(name, sizeof name, "q%lld", (long long)q->number);
    q->ok = patterns_add(&ps, name, q->letters, (int64_t)strlen(q->letters), false);
    if (q->ok && o.k >= ps.p[0].len) q->ok = fail("the number of errors must be smaller than the pattern's length");
    if (q->ok) {
        Printer p = {.g = q->g, .patterns = &ps, .colour = q->terminal};
        double start = now_ms();
        q->ok = search(q->g, &ps, &o, print_hits, &p);
        q->ms = now_ms() - start;
        char line[64];
        snprintf(line, sizeof line, "# %lld hit%s, %.2f ms\n", (long long)p.hits, p.hits == 1 ? "" : "s", q->ms);
        if (q->ok) out_str(line);
        printer_free(&p);
    }
    patterns_free(&ps);
}

/* --- an index in memory --------------------------------------------------- */
/* When the searches without an index have taken as long as building one, it is
 * built. So a long session gets fast by itself, and a short one never takes
 * more than twice as long as it had to. */
enum { MOST_LETTERS = 500000000 }; /* about 2 seconds and 700 MB */
static const double BUILD = 6e-6;  /* ms per letter on one thread */

typedef struct {
    Genome *g;
    int threads;
} Building;

static void build(void *ctx) {
    Building *b = ctx;
    index_build(b->g, b->threads);
}

static bool index_wanted(const Genome *g) {
    const char *method = setting("MINIDNA_INDEX");
    return !g->index.step && g->letters <= MOST_LETTERS && (!method || strcmp(method, "none"));
}

bool shell(Genome *g, int threads) {
    double spent = 0;
    bool terminal = isatty(STDIN_FILENO) && isatty(STDOUT_FILENO), ok = true;
    char *line = NULL, *word[3] = {NULL};
    size_t cap = 0;
    int64_t number = 1;
    if (terminal) out_str("Type a pattern and how many errors it may have, like ACGTACGTACGT 1; quit ends.\n");
    while (ok) {
        if (terminal) out_str("minidna> ");
        ok = out_flush();
        if (!ok || getline(&line, &cap, stdin) < 0) break;
        int n = split(line, word);
        if (!n) continue;
        if (n == 1 && !strcmp(word[0], "quit")) break;
        char error[512] = "a line holds a pattern and the number of errors, nothing else";
        Question q = {g, word[0], n > 1 ? word[1] : NULL, threads, terminal, false, number, 0};
        if (n < 3 && run_guarded(answer, &q, error, sizeof error) == RUN_DONE && q.ok) {
            number++;
            spent += q.ms;
            if (spent * threads > BUILD * (double)g->letters && index_wanted(g)) {
                ok = out_flush();
                run_guarded(build, &(Building){g, threads}, error, sizeof error); /* without memory for it, it goes on without */
                spent = 0;
            }
            continue;
        }
        out_str("# error: ");
        out_str(error);
        out_char('\n');
    }
    free(line); /* getline's */
    return ok;
}
