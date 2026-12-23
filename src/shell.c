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
        char line[64];
        snprintf(line, sizeof line, "# %lld hit%s, %.2f ms\n", (long long)p.hits, p.hits == 1 ? "" : "s", now_ms() - start);
        if (q->ok) out_str(line);
        printer_free(&p);
    }
    patterns_free(&ps);
}

bool shell(const Genome *g, int threads) {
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
        Question q = {g, word[0], n > 1 ? word[1] : NULL, threads, terminal, false, number};
        if (n < 3 && run_guarded(answer, &q, error, sizeof error) == RUN_DONE && q.ok) {
            number++;
            continue;
        }
        out_str("# error: ");
        out_str(error);
        out_char('\n');
    }
    free(line); /* getline's */
    return ok;
}
