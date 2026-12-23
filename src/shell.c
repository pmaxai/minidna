/* See shell.h and SPEC.md "Stages". */
#include "shell.h"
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

/* One search; false after a mistake in the line. */
static bool answer(const Genome *g, const char *letters, const char *errors, int threads, bool terminal, int64_t number) {
    SearchOptions o = {.threads = threads};
    if (errors && !parse_number(errors, &o.k)) return fail("the number of errors must be 0 or more, not %s", errors);
    Patterns ps = {0};
    char name[32];
    snprintf(name, sizeof name, "q%lld", (long long)number);
    bool ok = patterns_add(&ps, name, letters, (int64_t)strlen(letters), false);
    if (ok && o.k >= ps.p[0].len) ok = fail("the number of errors must be smaller than the pattern's length");
    if (ok) {
        Printer p = {.g = g, .patterns = &ps, .colour = terminal};
        double start = now_ms();
        ok = search(g, &ps, &o, print_hits, &p);
        char line[64];
        snprintf(line, sizeof line, "# %lld hit%s, %.2f ms\n", (long long)p.hits, p.hits == 1 ? "" : "s", now_ms() - start);
        if (ok) out_str(line);
        printer_free(&p);
    }
    patterns_free(&ps);
    return ok;
}

bool shell(const Genome *g, int threads) {
    bool terminal = isatty(STDIN_FILENO) && isatty(STDOUT_FILENO), ok = true;
    char *line = NULL, *word[3] = {NULL};
    size_t cap = 0;
    int64_t number = 1;
    if (terminal) out_str("Type a pattern and how many errors it may have, like ACGTACGTACGT 1; quit ends.\n");
    fail_quietly(true);
    while (ok) {
        if (terminal) out_str("minidna> ");
        ok = out_flush();
        if (!ok || getline(&line, &cap, stdin) < 0) break;
        int n = split(line, word);
        if (!n) continue;
        if (n == 1 && !strcmp(word[0], "quit")) break;
        bool good = n < 3 ? answer(g, word[0], n > 1 ? word[1] : NULL, threads, terminal, number)
                          : fail("a line holds a pattern and the number of errors, nothing else");
        number += good;
        if (!good) {
            out_str("# error: ");
            out_str(fail_text());
            out_char('\n');
        }
    }
    fail_quietly(false);
    free(line);
    return ok;
}
