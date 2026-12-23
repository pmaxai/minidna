/* The reference search: slow, simple, and right by construction. It defines
 * the answers of SPEC.md "What a hit is". Agents never change this file, and
 * nothing in src/ may use it or copy its results.
 *   oracle GENOME.fa PATTERNS.fa K all|best fwd|both iupac|plain [START END]
 * START and END: so many first and last letters must match exactly.          */
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef struct { char *id, *s; long n; } Rec;
typedef struct { Rec *r; long n; } Fa;
static void *xr(void *p, size_t n) { p = realloc(p, n ? n : 1); if (!p) exit(3); return p; }
static Fa load(const char *path) {
    FILE *f = fopen(path, "rb"); if (!f) exit(2);
    Fa a = {0}; int c, bol = 1; long cap = 0;
    while ((c = getc(f)) != EOF) {
        if (bol && c == '>') {
            a.r = xr(a.r, (size_t)(a.n + 1) * sizeof *a.r);
            char id[4096]; int k = 0, in = 1;
            while ((c = getc(f)) != EOF && c != '\n')
                if (in && !isspace(c)) { if (k < 4095) id[k++] = (char)c; } else in = 0;
            id[k] = 0; a.r[a.n++] = (Rec){strcpy(xr(NULL, (size_t)k + 1), id), xr(NULL, 1), 0};
            cap = 1; bol = 1; continue;
        }
        bol = c == '\n';
        if (isspace(c)) continue;
        if (!a.n) exit(2);
        Rec *r = &a.r[a.n - 1];
        if (r->n == cap) r->s = xr(r->s, (size_t)(cap = cap * 2 + 16));
        c = toupper(c); r->s[r->n++] = (char)(c == 'U' ? 'T' : c);
    }
    fclose(f); return a;
}
static const char *sets(char c) {
    switch (c) {
    case 'A': return "A"; case 'C': return "C"; case 'G': return "G"; case 'T': return "T";
    case 'R': return "AG"; case 'Y': return "CT"; case 'S': return "CG"; case 'W': return "AT";
    case 'K': return "GT"; case 'M': return "AC"; case 'B': return "CGT"; case 'D': return "AGT";
    case 'H': return "ACT"; case 'V': return "ACG"; case 'N': return "ACGT"; default: return "";
    }
}
static int match(char p, char t) { return t && strchr(sets(p), t) != NULL; }
static char comp(char c) {
    const char *a = "ACGTRYSWKMBDHVN", *b = "TGCAYRSWMKVHDBN", *q = strchr(a, c);
    return q ? b[q - a] : c;
}
/* cost[e], start[e]: the least edit distance of the pattern to any text
 * piece that ends at e, and the largest start among the pieces with it. */
static void dp(const char *p, long m, long es, long ee, const Rec *t, long *cost, long *start) {
    const long never = 1L << 40; /* row i = i letters of the pattern used */
    long *d = xr(NULL, (size_t)(m + 1) * sizeof *d), *s = xr(NULL, (size_t)(m + 1) * sizeof *s);
    for (long i = 0; i <= m; i++) d[i] = es || i > m - ee ? (i ? never : 0) : i, s[i] = 0;
    cost[0] = d[m]; start[0] = 0;
    for (long j = 1; j <= t->n; j++) {
        long dg = d[0], sg = s[0]; d[0] = 0; s[0] = j;
        for (long i = 1; i <= m; i++) {
            long c1 = dg + !match(p[i - 1], t->s[j - 1]), c2 = d[i] + 1, c3 = d[i - 1] + 1;
            if (i <= es || i > m - ee) { /* an exact letter: only a match will do */
                if (c1 != dg) c1 = never;
                c3 = never;
                if (i < es || i > m - ee || (i == es && es == m - ee)) c2 = never;
            }
            long b = c1 < c2 ? c1 : c2; if (c3 < b) b = c3;
            if (b > never) b = never;
            long st = -1;
            if (c1 == b && sg > st) st = sg;
            if (c2 == b && s[i] > st) st = s[i];
            if (c3 == b && s[i - 1] > st) st = s[i - 1];
            dg = d[i]; sg = s[i]; d[i] = b; s[i] = st;
        }
        cost[j] = d[m]; start[j] = s[m];
    }
    free(d); free(s);
}
/* turns off every end that is not reported in "best" mode */
static void best(long *cost, long n, long k) {
    for (long a = 0; a <= n;) {
        if (cost[a] > k) { a++; continue; }
        long b = a, m = a;
        while (b <= n && cost[b] <= k) { if (cost[b] < cost[m]) m = b; b++; }
        for (long i = a; i < b; i++) if (i != m) cost[i] = k + 1;
        a = b;
    }
}
int main(int argc, char **argv) {
    if (argc != 7 && argc != 9) return 2;
    long es = argc == 9 ? atol(argv[7]) : 0, ee = argc == 9 ? atol(argv[8]) : 0;
    Fa g = load(argv[1]), q = load(argv[2]); long k = atol(argv[3]);
    int all = !strcmp(argv[4], "all"), both = !strcmp(argv[5], "both"), iu = !strcmp(argv[6], "iupac");
    for (long i = 0; i < q.n; i++) {
        Rec *p = &q.r[i];
        if (p->n < 1 || k < 0 || es < 0 || ee < 0 || k >= p->n - es - ee) return 2;
        for (long x = 0; x < p->n; x++) if (!strchr(iu ? "ACGTRYSWKMBDHVN" : "ACGT", p->s[x])) return 2;
    }
    for (long i = 0; i < q.n; i++) {
        long m = q.r[i].n; char *p = q.r[i].s, *rc = xr(NULL, (size_t)m);
        for (long x = 0; x < m; x++) rc[x] = comp(p[m - 1 - x]);
        for (long r = 0; r < g.n; r++) {
            const Rec *t = &g.r[r]; size_t z = (size_t)(t->n + 1) * sizeof(long);
            long *c[2] = {xr(NULL, z), xr(NULL, z)}, *s[2] = {xr(NULL, z), xr(NULL, z)};
            for (int d = 0; d <= both; d++) { dp(d ? rc : p, m, d ? ee : es, d ? es : ee, t, c[d], s[d]); if (!all) best(c[d], t->n, k); }
            for (long e = 0; e <= t->n; e++) for (int d = 0; d <= both; d++) if (c[d][e] <= k)
                printf("%s\t%s\t%ld\t%ld\t%c\t%ld\n", q.r[i].id, t->id, s[d][e], e, "+-"[d], c[d][e]);
            free(c[0]); free(c[1]); free(s[0]); free(s[1]);
        }
        free(rc);
    }
    return 0;
}
