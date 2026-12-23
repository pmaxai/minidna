/* See seeds.h. */
#include "seeds.h"
#include "genome.h"
#include "util.h"
#include <math.h>
#include <string.h>

/* --- cutting -------------------------------------------------------------- */
/* Shares k + 1 "errors + 1" out among the parts as evenly as possible. Parts
 * that may have more errors get more letters, so all are about as rare. */
static void make_parts(int64_t m, int64_t k, int parts, Part *p) {
    static const double extra[SEED_MAX_ERRORS + 1] = {0, 3, 5.5}; /* letters an allowed error is worth */
    int64_t each = (k + 1) / parts, rest = (k + 1) % parts;
    double total = 0;
    for (int i = 0; i < parts; i++) {
        p[i].errors = (int32_t)(each + (i < rest) - 1);
        total += extra[p[i].errors];
    }
    double base = ((double)m - total) / parts, end = 0;
    if (base < 1) base = (double)m / parts, total = 0;
    for (int i = 0; i < parts; i++) {
        p[i].start = i ? p[i - 1].start + p[i - 1].len : 0;
        end += base + (total > 0 ? extra[p[i].errors] : 0);
        p[i].len = (int32_t)((i == parts - 1 ? m : (int64_t)(end + .5)) - p[i].start);
    }
}

static double pow4(int64_t n) { return (double)(1ull << (2 * n)); }

/* About how many words a part gives at one offset, where `len` letters are
 * left of it. Behind the part any letters may follow: *tail gets their number of choices. */
static double count_words(int letters, int64_t len, int errors, double *tail) {
    int64_t inside = max64(min64(letters, len), 0);
    *tail = pow4(letters - inside);
    if (!errors) return 1;
    double one = 1 + (len == letters ? 8.2 : 6) * (double)inside;
    return errors == 1 ? one : .36 * one * one + one;
}

/* Letters like N in the query multiply the words. */
static double count_choices(const Query *q, const Part *p, int offset, int letters) {
    double n = 1;
    int64_t end = min64(p->start + offset + letters, p->start + p->len);
    for (int64_t i = p->start + offset; i < end; i++) n *= __builtin_popcount(q->set[i]);
    return n;
}

double seeds_check_time(const Query *q, int64_t k) {
    if (q->words > 1 && k > SECTION_MOST_ERRORS) return 1 + .03 * (double)((q->m + 2 * k) * q->words); /* verify.c does it */
    double letters = (double)(min64(q->m, SECTION) + 2 * k) / 29;
    return .7 + .3 * letters * (q->m <= 32 ? 1 : 2);
}

/* Where a section (sections.h) says no to nearly all places, checking takes this share of the time. */
static const double WITH_SECTION = .6;

/* Nanoseconds for comparing the rest of an exact part, which nearly always ends it. */
static const double PER_EXACT_PART = 30;

/* The words of a part, for the next one of the same length with as many errors. */
typedef struct {
    int32_t len, errors;
    double words, listed;
} Counted;

Cut seeds_cut(const Query *q, int64_t k, Shape s, const SeedCosts *c, double limit, double *cost) {
    int letters = s.letters, step = s.step;
    Cut best = {0};
    *cost = limit;
    double check = c->per_candidate * seeds_check_time(q, k);
    double found = c->positions / pow4(letters); /* of one word, by chance */
    /* a shorter part would give too many words, or too many places for them */
    int least = s.open ? (letters < 6 ? letters : 6) + step - 1 : (letters > 4 ? letters - 4 : 0) + step;
    int64_t most = min64(min64(k + 1, SEED_MAX_PARTS), q->m / least);
    int64_t fewest = (k + 1 + SEED_MAX_ERRORS) / (SEED_MAX_ERRORS + 1), half = (k + 2) / 2;
    for (int64_t parts = most; parts >= fewest; parts--) {
        /* the best are as many as possible, or those that all have 1 or all have 2 errors */
        if (parts < most - 3 && parts > fewest + 1 && (parts < half - 1 || parts > half + 1)) continue;
        Part p[SEED_MAX_PARTS];
        make_parts(q->m, k, (int)parts, p);
        double listed = 0, words = 0, sure = 0, easy = 0; /* words: as if all had full length */
        Counted counted[4]; /* the parts differ in few ways */
        int ways = 0;
        for (int i = 0; i < parts && listed * c->per_word < *cost; i++) {
            Counted now = {.len = (int32_t)min64(p[i].len, 96), .errors = p[i].errors};
            int way = 0;
            while (way < ways && (counted[way].len != now.len || counted[way].errors != now.errors)) way++;
            bool again = q->plain && way < ways;
            double mine = again ? counted[way].words : 0, mine_listed = again ? counted[way].listed : 0;
            if (p[i].len < least) words = INFINITY;
            if (p[i].errors && step + letters + p[i].errors > 60) words = INFINITY;
            for (int o = 0; o < step && !again && listed + mine_listed < 1e6; o++) {
                double tail, n = count_words(letters, p[i].len - o, p[i].errors, &tail);
                if (!q->plain) n *= count_choices(q, &p[i], o, letters);
                mine += n * tail;
                mine_listed += s.open ? n : n * tail;
            }
            if (!again && ways < 4) now.words = mine, now.listed = mine_listed, counted[ways++] = now;
            words += mine;
            listed += mine_listed;
            /* further letters of an exact part are compared before the real check */
            double extra = !p[i].errors && q->plain ? mine * (1 - 1 / pow4(max64(0, min64(p[i].len, SEED_MOST_EXACT) - letters))) : 0;
            sure += extra;
            if (section_helps(max64(p[i].start, q->m - p[i].start - p[i].len), k)) easy += mine - extra;
        }
        if (!(listed < 1e6 && words < INFINITY && listed * c->per_word < *cost)) continue;
        double time = listed * c->per_word + found * ((words - sure - easy * (1 - WITH_SECTION)) * check + sure * PER_EXACT_PART);
        if (time < *cost) *cost = time, best = (Cut){(int)parts, listed, words / pow4(letters)};
    }
    if (!best.parts) *cost = INFINITY;
    return best;
}

/* --- listing -------------------------------------------------------------- */
typedef struct {
    Seeds *out;
    Seed seed;
    const uint8_t *set; /* of the part */
    const uint8_t *packed; /* the same letters if there is only one in each set, else NULL */
    int64_t at;            /* where the part begins in there */
    uint64_t match[4];  /* bit i: letter i of the part matches */
    uint64_t end;       /* the bit behind the last letter: everything goes from there on */
    int len;            /* letters of the part, at most 62 */
    int errors, letters;
    bool open; /* see Shape */
} Lister;

static void add_seed(Lister *l, uint32_t word, int letters) {
    if (l->out->count == l->out->cap) l->out->s = grow(l->out->s, &l->out->cap, l->out->count + 1, sizeof(Seed));
    Seed *s = &l->out->s[l->out->count++];
    *s = l->seed;
    s->word = word;
    s->letters = (uint8_t)letters;
}

/* All errors are used up and the word stands right before letter i of the
 * part: only the exact letters can follow, and anything behind the part. */
static void follow(Lister *l, int i, int depth, uint32_t word) {
    if (l->packed && i < l->len && depth < l->letters) {
        int n = l->len - i < l->letters - depth ? l->len - i : l->letters - depth; /* at most 16 */
        word |= (uint32_t)(genome_letters29(l->packed, l->at + i) & ((1ull << 2 * n) - 1)) << 2 * depth;
        i += n, depth += n;
    }
    for (; depth < l->letters && !(l->open && i >= l->len); depth++, i++) {
        uint32_t set = i >= l->len ? 15 : l->set[i];
        for (; set & (set - 1); set &= set - 1) follow(l, i + 1, depth + 1, word | (uint32_t)__builtin_ctz(set) << (2 * depth));
        word |= (uint32_t)__builtin_ctz(set) << (2 * depth);
    }
    add_seed(l, word, depth);
}

/* The same if it may stand before any of the letters in `state`. */
static void follow_all(Lister *l, uint64_t state, int depth, uint32_t word) {
    if (!(state & (state - 1))) {
        follow(l, __builtin_ctzll(state), depth, word);
        return;
    }
    if (depth == l->letters || (l->open && (state & l->end))) {
        add_seed(l, word, depth);
        return;
    }
    for (uint32_t c = 0; c < 4; c++) {
        uint64_t next = (state & l->match[c]) << 1 | (state & l->end);
        if (next) follow_all(l, next, depth + 1, word | c << (2 * depth));
    }
}

/* state[d]: bit i is set when the first i letters of the part can stand before
 * here with d errors. An automaton as in Wu & Manber (CACM 1992), walked
 * through for every word that keeps it alive. */
static void extend(Lister *l, const uint64_t *state, int depth, uint32_t word) {
    if (depth == l->letters) {
        add_seed(l, word, depth);
        return;
    }
    uint64_t fewer = 0; /* with errors left */
    for (int d = 0; d < l->errors; d++) fewer |= state[d];
    if (!fewer) {
        follow_all(l, state[l->errors], depth, word);
        return;
    }
    if (l->open && ((state[l->errors] | fewer) & l->end)) { /* through the part: every letter fits from here on */
        add_seed(l, word, depth);
        return;
    }
    for (uint32_t c = 0; c < 4; c++) {
        uint64_t next[SEED_MAX_ERRORS + 1], alive = 0;
        for (int d = 0; d <= l->errors; d++) {
            next[d] = (state[d] & l->match[c]) << 1 | (state[d] & l->end);
            /* An extra letter before the first letter is never needed: it counts as
             * the previous part's, or the hit starts behind it. */
            if (d) next[d] |= state[d - 1] << 1 | (state[d - 1] & ~1ull) | next[d - 1] << 1;
            next[d] &= l->end * 2 - 1;
            alive |= next[d];
        }
        if (alive) extend(l, next, depth + 1, word | c << (2 * depth));
    }
}

static void list_part(Seeds *out, const Query *q, uint32_t index, const Part *p, int part, Shape s) {
    int letters = s.letters;
    for (int o = 0; o < s.step; o++) {
        Lister l = {.out = out, .errors = p->errors, .letters = letters, .seed = {.query = (uint16_t)index, .at = p->start + o, .part = (uint8_t)part}, .open = s.open};
        /* no letters before the first part, so no errors there either; the same behind the last one */
        l.seed.before = (uint8_t)(p->start ? ALL_ERRORS : p->errors);
        l.seed.after = (uint8_t)(p->start + p->len < q->m ? ALL_ERRORS : p->errors);
        /* without errors only the letters from the offset on are needed */
        int from = p->errors ? 0 : (int)min64(o, p->len), len = (int)min64(p->len - from, 62);
        l.set = q->set + p->start + from;
        l.packed = q->plain ? q->packed : NULL;
        l.at = p->start + from;
        l.len = len;
        l.end = 1ull << len;
        for (int i = 0; p->errors && i < len; i++)
            for (int c = 0; c < 4; c++)
                if (l.set[i] >> c & 1) l.match[c] |= 1ull << i;
        uint64_t state[SEED_MAX_ERRORS + 1] = {0};
        for (int d = 0; d <= p->errors; d++)
            for (int i = (int)max64(o - from - d, 0); i <= min64(o - from + d, len); i++)
                if (i || o == from) state[d] |= 1ull << i;
        if (!p->errors) {
            int left = (int)min64(from, max64(0, SEED_MOST_EXACT - letters));
            l.seed.left = (uint8_t)left;
            l.seed.len = (uint8_t)min64(SEED_MOST_EXACT, p->len - from + left);
            for (int i = 0; i < l.seed.len; i++)
                if (l.set[i - left] & (l.set[i - left] - 1)) l.seed.len = 0;
        }
        extend(&l, state, 0, 0);
    }
}

/* Makes room for `need` sections, new ones all 0; returns the array. */
static void *more_sections(void *all, int64_t *count, int64_t *cap, int64_t need, size_t size) {
    if (need <= *count) return all;
    all = grow(all, cap, need, size);
    memset((char *)all + (size_t)*count * size, 0, (size_t)(need - *count) * size);
    *count = need;
    return all;
}

/* Those next to a part, where the longer side is: whether the part itself fits is known already. */
static LongSection long_section(const Query *q, const Part *p) {
    int64_t behind = p->start + p->len, from = q->m - behind >= p->start ? min64(behind, q->m - SECTION) : max64(p->start - SECTION, 0);
    LongSection s = {{.m = SECTION}, from};
    int shift = (int)(from % 64);
    for (int code = 0; code < 4; code++) {
        const uint64_t *eq = q->eq + code * q->words + from / 64;
        s.rows.high[code] = shift ? eq[0] >> shift | eq[1] << (64 - shift) : eq[0];
    }
    return s;
}

void seeds_list(Seeds *out, const Query *q, uint32_t index, int64_t k, Cut cut, Shape s) {
    Part p[SEED_MAX_PARTS];
    make_parts(q->m, k, cut.parts, p);
    out->parts = k + 1;
    int64_t first = index * out->parts, need = first + out->parts;
    bool some = k <= SECTIONS_MOST_ERRORS, whole = k <= SECTION_MOST_ERRORS && q->words > 1;
    if (some) out->section = more_sections(out->section, &out->sections, &out->section_cap, need, sizeof *out->section);
    if (whole) out->whole = more_sections(out->whole, &out->wholes, &out->whole_cap, need, sizeof *out->whole);
    for (int i = 0; i < cut.parts; i++) {
        /* a longer exact part says enough, and its section may be far away */
        if (some && (p[i].errors || p[i].len <= SEED_MAX_LETTERS))
            out->section[first + i] = section_make(q, p[i].start, p[i].start + p[i].len, p[i].errors, k);
        if (whole) out->whole[first + i] = long_section(q, &p[i]);
        list_part(out, q, index, &p[i], i, s);
    }
}

void seeds_free(Seeds *s) {
    xfree(s->s);
    xfree(s->section);
    xfree(s->whole);
    *s = (Seeds){0};
}
