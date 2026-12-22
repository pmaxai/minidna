#include "genome.h"
#include <ctype.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xrealloc(void *p, size_t n) {
    p = realloc(p, n ? n : 1);
    if (!p) {
        fputs("error: out of memory\n", stderr);
        exit(3);
    }
    return p;
}

static uint8_t code_of(int c) {
    switch (c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return 4;
    }
}

static Record *new_record(Genome *g, const char *id, size_t id_len) {
    g->rec = xrealloc(g->rec, (size_t)(g->count + 1) * sizeof *g->rec);
    Record *r = &g->rec[g->count++];
    memset(r, 0, sizeof *r);
    r->id = xrealloc(NULL, id_len + 1);
    memcpy(r->id, id, id_len);
    r->id[id_len] = 0;
    return r;
}

typedef struct {
    int64_t code_cap, text_cap;
} Caps;

static void add_letters(Record *r, const char *s, size_t n, bool keep, Caps *cap) {
    if (r->len + (int64_t)n > cap->code_cap) {
        cap->code_cap = (r->len + (int64_t)n) * 2;
        r->code = xrealloc(r->code, (size_t)cap->code_cap);
        if (keep) r->text = xrealloc(r->text, (size_t)cap->code_cap);
    }
    for (size_t i = 0; i < n; i++) {
        int c = (unsigned char)s[i];
        if (isspace(c)) continue;
        c = toupper(c);
        if (c == 'U') c = 'T';
        r->code[r->len] = code_of(c);
        if (keep) r->text[r->len] = (char)c;
        r->len++;
    }
}

bool genome_add(Genome *g, const char *id, const char *letters) {
    Caps cap = {0};
    add_letters(new_record(g, id, strlen(id)), letters, strlen(letters), true, &cap);
    return true;
}

bool genome_load(Genome *g, const char *path, bool keep_text) {
    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "error: cannot open %s: %s\n", path, strerror(errno));
        return false;
    }
    char *line = NULL;
    size_t line_cap = 0;
    ssize_t n;
    Record *r = NULL;
    Caps cap = {0};
    bool ok = true;
    while (ok && (n = getline(&line, &line_cap, f)) >= 0) {
        if (n > 0 && line[0] == '>') {
            size_t e = 1;
            while (e < (size_t)n && !isspace((unsigned char)line[e])) e++;
            r = new_record(g, line + 1, e - 1);
            cap = (Caps){0};
        } else if (r) {
            add_letters(r, line, (size_t)n, keep_text, &cap);
        } else {
            for (ssize_t i = 0; i < n; i++) ok = ok && isspace((unsigned char)line[i]);
        }
    }
    if (ok && ferror(f)) ok = false;
    free(line);
    fclose(f);
    if (!ok) fprintf(stderr, "error: %s is not a FASTA file (it must start with '>')\n", path);
    return ok;
}

void genome_free(Genome *g) {
    for (int64_t i = 0; i < g->count; i++) {
        free(g->rec[i].id);
        free(g->rec[i].code);
        free(g->rec[i].text);
    }
    free(g->rec);
    *g = (Genome){0};
}
