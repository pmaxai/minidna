/* See align.h. How far an alignment gets with e errors on each diagonal follows from how far it gets with
 * e - 1 (Ukkonen, Information and Control 1985; Myers, Algorithmica 1986), so with few errors nearly all
 * work is comparing equal letters, 8 at a time.
 * Where the table for that would get too large, the pattern is halved and the
 * place where the best alignment crosses the middle is found from both ends
 * (Hirschberg, CACM 1975). */
#include "align.h"
#include "output.h"
#include "util.h"
#include <string.h>

enum { MOST_ERRORS = 2000, FEW_ERRORS = 30 }; /* for the table; for one on the stack */

static void finish(Cigar *c) {
    if (!c->times) return;
    c->text = grow(c->text, &c->cap, c->len + 24, 1);
    char *end = out_digits(c->text + c->len, (uint64_t)c->times);
    *end++ = c->open;
    c->len = end - c->text;
    c->times = 0;
}

static void add(Cigar *c, char what, int64_t times) {
    if (what != c->open) finish(c);
    c->open = what;
    c->times += times;
}

static int same(uint8_t set, uint8_t code) { return set >> code & 1; }

/* How many letters from the beginning are the same, of up to n. */
static int64_t same_letters(const uint8_t *set, const uint8_t *code, int64_t n) {
    int64_t i = 0;
    for (; i + 8 <= n; i += 8) {
        uint64_t s, c;
        memcpy(&s, set + i, 8), memcpy(&c, code + i, 8);
        const uint64_t ones = 0x0101010101010101u;
        /* the bit of each code, 1 << code, from its lowest three bits; a 4 gives a bit that no set has */
        const uint64_t low = c & ones, high = c >> 1 & ones, none = c >> 2 & ones;
        uint64_t bit = (low ^ ones) & (high ^ ones);
        bit |= (low & ~high) << 1 | (high & ~low) << 2 | (low & high) << 3;
        bit = (bit & ~none) | none << 4;
        const uint64_t both = s & bit, differ = (both - ones) & ~both & ones << 7;
        if (differ) {
            if (__BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__) break;
            return i + __builtin_ctzll(differ) / 8;
        }
    }
    while (i < n && same(set[i], code[i])) i++;
    return i;
}

/* far[e * (e + 1) + d]: how many letters of the pattern an alignment with e errors can use up at most if it ends on
 * diagonal d, where d more letters of the genome are used. The table has (c + 1) * (c + 1) entries. */
enum { NOWHERE = INT32_MIN / 2 };
static int32_t get(const int32_t *far, int64_t e, int64_t d) { return d < -e || d > e ? NOWHERE : far[e * (e + 1) + d]; }

/* How far the e-th error leads, before equal letters follow, and which one is best. */
static int32_t step(const int32_t *far, int64_t e, int64_t d, char *what) {
    const int32_t changed = get(far, e - 1, d) + 1, missing = get(far, e - 1, d + 1) + 1, extra = get(far, e - 1, d - 1);
    int32_t best = changed;
    *what = 'X';
    if (missing > best) best = missing, *what = 'I';
    if (extra > best) best = extra, *what = 'D';
    return best;
}

/* The distance has to be c. */
static void solve_few(Cigar *out, const uint8_t *set, int64_t m, const uint8_t *code, int64_t n, int64_t c) {
    int32_t few[(FEW_ERRORS + 1) * (FEW_ERRORS + 1)], *far = c <= FEW_ERRORS ? few : xmalloc((size_t)((c + 1) * (c + 1)) * sizeof *far);
    char what;
    far[0] = (int32_t)same_letters(set, code, min64(m, n));
    for (int64_t e = 1; e <= c; e++)
        for (int64_t d = -e; d <= e; d++) {
            int64_t i = step(far, e, d, &what), left = c - e, end = n - m;
            const int64_t most = min64(m, n - d); /* a step beyond the end is never on the way with the fewest errors */
            if (i < 0 || i + d < 0 || d < end - left || d > end + left || i > most) i = i > most ? most : NOWHERE;
            else i += same_letters(set + i, code + i + d, most - i);
            far[e * (e + 1) + d] = (int32_t)i;
        }
    /* back from the end; far then holds the way: after e errors, error and equal letters */
    int32_t *way = far;
    char *errors = xmalloc((size_t)c + 1);
    for (int64_t e = c, d = n - m; e; e--) {
        const int32_t from = step(far, e, d, &what), run = get(far, e, d) - from;
        errors[e] = what;
        d += what == 'I' ? 1 : what == 'D' ? -1 : 0;
        way[e * (e + 2)] = run; /* the last entry of its row, which isn't needed any more */
    }
    if (far[0]) add(out, '=', far[0]);
    for (int64_t e = 1; e <= c; e++) {
        add(out, errors[e], 1);
        if (way[e * (e + 2)]) add(out, '=', way[e * (e + 2)]);
    }
    xfree(errors);
    if (far != few) xfree(far);
}

/* Two sequences read forwards (step 1) or backwards from their last letters (step -1). */
typedef struct {
    const uint8_t *set, *code;
    int64_t m, n;
    int step;
} Pair;

/* Row i of the table: d[c + j - i] = the distance of the first i letters of the
 * pattern and the first j of the genome, for |j - i| <= c; more than c counts as c + 1.
 * Computes rows 1..rows. */
static void band(const Pair *p, int64_t c, int64_t rows, int32_t *d) {
    int64_t width = 2 * c + 1;
    int32_t far = (int32_t)c + 1;
    for (int64_t x = 0; x < width; x++) d[x] = x < c || x - c > p->n ? far : (int32_t)(x - c);
    for (int64_t i = 1; i <= rows; i++) {
        uint8_t set = p->set[(i - 1) * p->step];
        for (int64_t x = 0; x < width; x++) {
            int64_t j = i + x - c;
            int32_t best = far;
            if (j >= 0 && j <= p->n) {
                if (j > 0) best = d[x] + !same(set, p->code[(j - 1) * p->step]);
                if (x + 1 < width && d[x + 1] + 1 < best) best = d[x + 1] + 1;
                if (x > 0 && d[x - 1] + 1 < best) best = d[x - 1] + 1;
            }
            d[x] = best < far ? best : far;
        }
    }
}

/* One letter of the pattern, and at least as many of the genome. */
static void solve_letter(Cigar *out, uint8_t set, const uint8_t *code, int64_t n) {
    int64_t j = 0;
    while (j < n && !same(set, code[j])) j++;
    const int64_t before = j < n ? j : 0;
    if (before) add(out, 'D', before);
    add(out, j < n ? '=' : 'X', 1);
    if (n - 1 - before) add(out, 'D', n - 1 - before);
}

static void solve(Cigar *out, const uint8_t *set, int64_t m, const uint8_t *code, int64_t n, int64_t c) {
    if (!m || !n || !c) {
        if (m && n) add(out, '=', m);
        else add(out, m ? 'I' : 'D', m + n);
        return;
    }
    if (c <= MOST_ERRORS) {
        solve_few(out, set, m, code, n, c);
        return;
    }
    if (m == 1) {
        solve_letter(out, *set, code, n);
        return;
    }
    Pair p = {set, code, m, n, 1};
    int64_t width = 2 * c + 1;
    int32_t *d = xmalloc((size_t)width * sizeof *d);
    int64_t half = m / 2, x = 0;
    int32_t *e = xmalloc((size_t)width * sizeof *e);
    Pair q = {set + m - 1, code + n - 1, m, n, -1};
    band(&p, c, half, d);
    band(&q, c, m - half, e);
    /* the same cell from the other side: j letters before it, n - j behind */
    int64_t j = 0;
    for (; x < width; x++) {
        j = half + x - c;
        int64_t y = c + (n - j) - (m - half);
        if (j >= 0 && j <= n && y >= 0 && y < width && d[x] + e[y] == c) break;
    }
    int64_t first = d[x];
    xfree(d);
    xfree(e);
    solve(out, set, half, code, j, first);
    solve(out, set + half, m - half, code + j, n - j, c - first);
}

void align(Cigar *out, const uint8_t *set, int64_t m, const uint8_t *code, int64_t n, int64_t cost, int64_t start, int64_t end) {
    if (start) add(out, '=', start);
    solve(out, set + start, m - start - end, code + start, n - start - end, cost);
    if (end) add(out, '=', end);
    finish(out);
    out->text = grow(out->text, &out->cap, out->len + 1, 1);
    out->text[out->len] = 0;
}
