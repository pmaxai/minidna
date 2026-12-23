/* See print.h. */
#include "print.h"
#include "output.h"
#include "util.h"
#include <stdlib.h>

void printer_free(Printer *p) {
    xfree(p->cigar.text);
    xfree(p->set);
    xfree(p->code);
}

static const char *cigar_of(Printer *p, const Pattern *q, const Hit *h) {
    int64_t n = h->end - h->start;
    p->set = grow(p->set, &p->set_cap, q->len, 1);
    p->code = grow(p->code, &p->code_cap, n, 1);
    for (int64_t i = 0; i < q->len; i++) p->set[i] = h->strand ? complement_set(q->set[q->len - 1 - i]) : q->set[i];
    genome_codes(p->g, p->g->rec[h->record].start + h->start, n, p->code);
    p->cigar.len = 0;
    align(&p->cigar, p->set, q->len, p->code, n, h->cost, h->strand ? p->exact_end : p->exact_start, h->strand ? p->exact_start : p->exact_end);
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

void print_hits(void *printer, int64_t pattern, const Hit *h, int64_t n) {
    Printer *p = printer;
    const Pattern *q = &p->patterns->p[pattern];
    p->hits += n;
    for (int64_t i = 0; i < n; i++) {
        out_str(q->name);
        out_char('\t');
        out_str(p->g->rec[h[i].record].name);
        out_char('\t');
        out_int(h[i].start);
        out_char('\t');
        out_int(h[i].end);
        out_str(h[i].strand ? "\t-\t" : "\t+\t");
        out_int(h[i].cost);
        if (p->align) {
            out_char('\t');
            out_str(cigar_of(p, q, &h[i]));
        }
        out_char('\n');
        if (p->colour) print_letters(p, q, &h[i]);
    }
}
