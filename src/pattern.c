/* See pattern.h. */
#include "pattern.h"
#include "genome.h"
#include "util.h"
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

static uint8_t set_of(int c, bool iupac) {
    enum { A = 1, C = 2, G = 4, T = 8 };
    switch (toupper(c)) {
    case 'A': return A;
    case 'C': return C;
    case 'G': return G;
    case 'T': case 'U': return T;
    default: break;
    }
    if (!iupac) return 0;
    switch (toupper(c)) {
    case 'R': return A | G;
    case 'Y': return C | T;
    case 'S': return C | G;
    case 'W': return A | T;
    case 'K': return G | T;
    case 'M': return A | C;
    case 'B': return C | G | T;
    case 'D': return A | G | T;
    case 'H': return A | C | T;
    case 'V': return A | C | G;
    case 'N': return A | C | G | T;
    default: return 0;
    }
}

bool patterns_add(Patterns *ps, const char *name, const char *letters, int64_t n, bool iupac) {
    enum { WORTH_A_TABLE = 256 }; /* letters */
    uint8_t *set = xmalloc((size_t)n);
    uint8_t sets[256];
    for (int c = 0; n > WORTH_A_TABLE && c < 256; c++) sets[c] = set_of(c, iupac);
    int64_t len = 0;
    for (int64_t i = 0; i < n; i++) {
        int c = (unsigned char)letters[i];
        set[len] = n > WORTH_A_TABLE ? sets[c] : set_of(c, iupac);
        if (!set[len] && isspace(c)) continue;
        if (!set[len]) {
            xfree(set);
            const char *hint = !iupac && set_of(c, true) ? " (use --iupac for letters like N and R)" : "";
            const char *may = iupac ? "A, C, G, T, U and the IUPAC letters" : "A, C, G, T and U";
            if (isprint(c)) return fail("pattern %s holds '%c'; it may only hold %s%s", name, c, may, hint);
            return fail("pattern %s holds the byte %d; it may only hold %s", name, c, may);
        }
        len++;
    }
    if (!len) {
        xfree(set);
        return fail("pattern %s is empty", name);
    }
    ps->p = grow(ps->p, &ps->cap, ps->count + 1, sizeof *ps->p);
    size_t z = strlen(name) + 1;
    ps->p[ps->count] = (Pattern){memcpy(xmalloc(z), name, z), len, set};
    ps->count++;
    return true;
}

bool patterns_load(Patterns *ps, const char *path, bool iupac) {
    FileData f;
    if (!file_load(&f, path)) return false;
    Genome g = {0};
    bool ok = !mdna_is(f.data, f.size) || fail("%s is a packed genome; patterns come from a FASTA file", path);
    ok = ok && fasta_parse(&g, f.data, f.size, path);
    if (ok && !g.records) ok = fail("%s holds no patterns", path);
    for (int64_t i = 0; ok && i < g.records; i++) {
        char *text = xmalloc((size_t)g.rec[i].len);
        genome_text(&g, g.rec[i].start, g.rec[i].len, text);
        ok = patterns_add(ps, g.rec[i].name, text, g.rec[i].len, iupac);
        xfree(text);
    }
    genome_close(&g);
    file_free(&f);
    return ok;
}

void patterns_free(Patterns *ps) {
    for (int64_t i = 0; i < ps->count; i++) {
        xfree(ps->p[i].name);
        xfree(ps->p[i].set);
    }
    xfree(ps->p);
    *ps = (Patterns){0};
}
