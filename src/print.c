/* See print.h. */
#include "print.h"
#include "output.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

void printer_free(Printer *p) {
    xfree(p->cigar.text);
    xfree(p->set);
    xfree(p->code);
}

/* The pattern as it lies on the minus strand. */
static void turn_around(Printer *p, const Pattern *q) {
    p->set = grow(p->set, &p->set_cap, q->len, 1);
    for (int64_t i = 0; i < q->len; i++) p->set[i] = complement_set(q->set[q->len - 1 - i]);
}

/* After turn_around. */
static const char *cigar_of(Printer *p, const Pattern *q, const Hit *h) {
    int64_t n = h->end - h->start;
    p->code = grow(p->code, &p->code_cap, n, 1);
    genome_codes(p->g, p->g->rec[h->record].start + h->start, n, p->code);
    p->cigar.len = 0;
    align(&p->cigar, h->strand ? p->set : q->set, q->len, p->code, n, h->cost, h->strand ? p->exact_end : p->exact_start, h->strand ? p->exact_start : p->exact_end);
    return p->cigar.text;
}

/* Changed letters red, extra ones yellow, missing ones as a red dash. */
static void print_letters(Printer *p, const Pattern *q, const Hit *h) {
    out_str("    ");
    int64_t at = 0;
    char *end;
    for (const char *c = cigar_of(p, q, h); *c; c = end + 1) {
        int64_t times = strtoll(c, &end, 10);
        out_str(*end == '=' ? "\x1b[32m" : *end == 'D' ? "\x1b[1;33m" : "\x1b[1;31m");
        for (int64_t i = 0; i < times; i++) out_char(*end == 'I' ? '-' : "ACGTN"[p->code[at++]]);
    }
    out_str("\x1b[0m\n");
}

/* A line for each hit, up to the cost; `line` has room for that behind the names. */
static char *print_columns(char *line, const Hit *h) {
    line = out_digits(line, (uint64_t)h->start);
    *line++ = '\t';
    line = out_digits(line, (uint64_t)h->end);
    *line++ = '\t', *line++ = h->strand ? '-' : '+', *line++ = '\t';
    return out_digits(line, (uint64_t)h->cost);
}

void print_hits(void *printer, int64_t pattern, const Hit *h, int64_t n) {
    Printer *p = printer;
    const Pattern *q = &p->patterns->p[pattern];
    p->hits += n;
    if (p->align || p->colour) turn_around(p, q);
    enum { COLUMNS = 80 }; /* more than three numbers and what stands between them */
    const size_t name = strlen(q->name);
    size_t record = 0;
    for (int64_t i = 0; i < n; i++) {
        const char *in = p->g->rec[h[i].record].name;
        if (!i || h[i].record != h[i - 1].record) record = strlen(in);
        char *line = out_room(name + record + COLUMNS);
        if (line) {
            memcpy(line, q->name, name), line += name, *line++ = '\t';
            memcpy(line, in, record), line += record, *line++ = '\t';
        } else { /* very long names */
            out_bytes(q->name, name), out_char('\t');
            out_bytes(in, record), out_char('\t');
            line = out_room(COLUMNS);
        }
        out_until(print_columns(line, &h[i]));
        if (p->align) {
            out_char('\t');
            out_str(cigar_of(p, q, &h[i]));
        }
        out_char('\n');
        if (p->colour) print_letters(p, q, &h[i]);
    }
}
