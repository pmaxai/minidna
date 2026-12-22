/* Makes test data. The same seed gives the same data on every machine.
 *   gen genome SEED LETTERS RECORDS > g.fa     random letters with old copies,
 *                                              short tandem repeats and N runs
 *   gen patterns SEED COUNT LENGTH ERRORS g.fa > p.fa
 *       pieces of g.fa with up to ERRORS changes (a shift costs
 *       2 errors, so the piece is found with -k 2*ERRORS); header: id record start strand */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static uint64_t x;
static uint64_t rnd(void) { uint64_t z = (x += 0x9e3779b97f4a7c15u); z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebu; return z ^ (z >> 31); }
static long below(long n) { return (long)(rnd() % (uint64_t)n); }
int main(int argc, char **argv) {
    if (argc < 5) return 2;
    x = strtoull(argv[2], NULL, 10);
    if (!strcmp(argv[1], "genome")) {
        long n = atol(argv[3]), recs = atol(argv[4]), at = 0; char *g = malloc((size_t)n + 1); if (!g) return 3;
        while (at < n) {
            long k = below(100), len;
            if (k < 80 || at < 5000) { len = 200 + below(2000); for (long i = 0; i < len && at < n; ) {
                uint64_t r = rnd(); for (int b = 0; b < 32 && i < len && at < n; b++, i++, r >>= 2) g[at++] = "ACGT"[r & 3]; } }
            else if (k < 95) { len = 100 + below(3000); long f = below(at); int rc = (int)below(2); long lim = at;
                for (long i = 0; i < len && at < n; i++) { long s = rc ? f - i : f + i; if (s < 0 || s >= lim) break;
                    char c = g[s]; if (rc) c = c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : c == 'G' ? 'C' : c;
                    g[at++] = below(20) ? c : "ACGT"[below(4)]; } }
            else if (k < 99) { char u[6]; long ul = 1 + below(6); for (long i = 0; i < ul; i++) u[i] = "ACGT"[below(4)];
                len = 20 + below(200); for (long i = 0; i < len && at < n; i++) g[at++] = u[i % ul]; }
            else { len = 1 + below(300); for (long i = 0; i < len && at < n; i++) g[at++] = 'N'; }
        }
        for (long r = 0; r < recs; r++) { long a = n / recs * r, b = r == recs - 1 ? n : n / recs * (r + 1);
            printf(">chr%ld synthetic\n", r + 1);
            for (; a < b; a += 80) { fwrite(g + a, 1, (size_t)(b - a < 80 ? b - a : 80), stdout); putchar('\n'); } }
        return 0;
    }
    if (argc != 7) return 2;
    long count = atol(argv[3]), m = atol(argv[4]), k = atol(argv[5]);
    FILE *f = fopen(argv[6], "rb"); if (!f) return 2;
    fseek(f, 0, SEEK_END); long z = ftell(f); rewind(f);
    char *s = malloc((size_t)z + 1), *g = malloc((size_t)z + 1); if (!s || !g || fread(s, 1, (size_t)z, f) != (size_t)z) return 3;
    s[z] = 0; long recs = 0, n = 0; char (*id)[64] = NULL; long *from = NULL;
    for (long i = 0; i < z; ) {
        if (s[i] == '>') { id = realloc(id, (size_t)(recs + 1) * 64); from = realloc(from, (size_t)(recs + 2) * sizeof *from);
            int l = 0; for (i++; i < z && s[i] > ' '; i++) if (l < 63) id[recs][l++] = s[i];
            id[recs][l] = 0; from[recs++] = n; while (i < z && s[i] != '\n') i++; }
        else { if (s[i] > ' ') g[n++] = s[i] >= 'a' ? (char)(s[i] - 32) : s[i]; i++; }
    }
    if (!recs || n < m) return 2;
    from[recs] = n;
    char *p = malloc((size_t)(m + 1));
    for (long c = 0; c < count; ) {
        long a = below(n - m + 1), r = 0; while (from[r + 1] <= a) r++;
        if (a + m > from[r + 1] || strspn(g + a, "ACGT") < (size_t)m) continue;
        int rc = (int)below(2); memcpy(p, g + a, (size_t)m); long len = m;
        for (long e = below(k + 1); e > 0; e--) { long i = below(len), t = below(3);
            if (t == 1 && i) { memmove(p + 1, p, (size_t)i); p[0] = "ACGT"[below(4)]; continue; }
            p[i] = "ACGT"[below(4)]; }
        printf(">q%ld %s %ld %c\n", ++c, id[r], a - from[r], "+-"[rc]);
        for (long i = 0; i < len; i++) { char q = rc ? p[len - 1 - i] : p[i];
            putchar(rc ? (q == 'A' ? 'T' : q == 'T' ? 'A' : q == 'C' ? 'G' : 'C') : q); }
        putchar('\n');
    }
    return 0;
}
