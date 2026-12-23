/* FASTA as it comes: any line width, CRLF, blank lines, lower case, U for T,
 * other letters (kept as runs), empty records. See genome.h. */
#include "genome.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

enum { OTHER = 4, SPACE = 5 };

typedef struct {
    Genome *g;
    uint8_t *packed;
    int64_t rec_cap, run_cap;
    uint8_t code[256]; /* 0-3, OTHER or SPACE */
} Parser;

static void fill_codes(uint8_t code[256]) {
    memset(code, OTHER, 256);
    for (const char *s = " \t\r\n\v\f"; *s; s++) code[(uint8_t)*s] = SPACE;
    for (int i = 0; i < 4; i++) code[(uint8_t) "ACGT"[i]] = code[(uint8_t) "acgt"[i]] = (uint8_t)i;
    code['U'] = code['u'] = 3;
}

static void add_other(Parser *p, uint8_t c) {
    Genome *g = p->g;
    if (c >= 'a' && c <= 'z') c = (uint8_t)(c - 32);
    Run *last = g->runs ? &g->run[g->runs - 1] : NULL;
    if (last && last->letter == c && last->start + last->len == g->letters) {
        last->len++;
    } else {
        g->run = grow(g->run, &p->run_cap, g->runs + 1, sizeof *g->run);
        g->run[g->runs++] = (Run){g->letters, 1, c};
    }
    g->letters++; /* the packed letter stays 0 */
}

static void add_letter(Parser *p, uint8_t c) {
    uint8_t code = p->code[c];
    if (code == SPACE) return;
    if (code == OTHER) {
        add_other(p, c);
        return;
    }
    int64_t n = p->g->letters++;
    p->packed[n / 4] |= (uint8_t)(code << (n % 4 * 2));
}

static void add_line(Parser *p, const uint8_t *s, const uint8_t *e) {
    while (s < e) {
        while (s < e && p->g->letters % 4) add_letter(p, *s++);
        int64_t n = p->g->letters;
        while (e - s >= 4) {
            uint8_t a = p->code[s[0]], b = p->code[s[1]], c = p->code[s[2]], d = p->code[s[3]];
            if ((a | b | c | d) > 3) break;
            p->packed[n / 4] = (uint8_t)(a | b << 2 | c << 4 | d << 6);
            n += 4;
            s += 4;
        }
        p->g->letters = n;
        if (s < e) add_letter(p, *s++);
    }
}

static void add_record(Parser *p, const uint8_t *s, const uint8_t *e) {
    Genome *g = p->g;
    int64_t n = 0;
    while (s + n < e && p->code[s[n]] != SPACE) n++;
    g->rec = grow(g->rec, &p->rec_cap, g->records + 1, sizeof *g->rec);
    Record *r = &g->rec[g->records++];
    *r = (Record){xmalloc((size_t)n + 1), g->letters, 0};
    memcpy(r->name, s, (size_t)n);
    r->name[n] = 0;
}

bool fasta_parse(Genome *g, const char *data, int64_t size, const char *path) {
    Parser p = {.g = g};
    fill_codes(p.code);
    /* every letter takes at least a byte in the file; untouched pages cost nothing */
    p.packed = xcalloc(1, (size_t)(size / 4 + 1 + PACKED_PAD));
    g->packed = p.packed;
    const uint8_t *s = (const uint8_t *)data, *end = s + size;
    while (s < end) {
        const uint8_t *e = memchr(s, '\n', (size_t)(end - s));
        if (!e) e = end;
        if (*s == '>') {
            if (g->records) g->rec[g->records - 1].len = g->letters - g->rec[g->records - 1].start;
            add_record(&p, s + 1, e);
        } else {
            add_line(&p, s, e);
            if (!g->records && g->letters) return fail("%s is not a FASTA file (it must start with '>')", path);
        }
        s = e + 1;
    }
    if (g->records) g->rec[g->records - 1].len = g->letters - g->rec[g->records - 1].start;
    return true;
}
