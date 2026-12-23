/* See seeds.h. */
#include "seeds.h"
#include "genome.h"
#include "util.h"
#include <math.h>
#include <string.h>

/* --- cutting -------------------------------------------------------------- */
/* How many letters more a part with so many errors gets. */
static double extra_letters(int64_t errors) { return errors <= 0 ? 0 : errors == 1 ? 3 : errors == 2 ? 5.5 : 7.5; }

/* How much a letter of the query says: all of it, or less if it stands for several, nothing for N. */
static double weight(const Query *q, int64_t i) {
    static const double by_choices[] = {1, 1, .5, .21, 0};
    return q->plain ? 1 : by_choices[__builtin_popcount(q->set[i])];
}

/* Letters like N in the query multiply the words. */
static double count_choices(const Query *q, const Part *p, int offset, int letters) {
    double n = 1;
    int64_t end = min64(p->start + offset + letters, p->start + p->len);
    for (int64_t i = p->start + offset; i < end; i++) n *= __builtin_popcount(q->set[i]);
    return n;
}

static bool is_plain(const Query *q, const Part *p) {
    uint8_t several = 0;
    for (int64_t i = p->start; i < p->start + p->len; i++) several |= q->set[i] & (q->set[i] - 1);
    return !several;
}

/* Where the words of a part begin: behind letters like N if there is room,
 * because those multiply the words. */
static int choose_skip(const Query *q, const Part *p, Shape s) {
    int64_t most = min64(p->len, 60 - p->errors) - s.letters - s.step;
    double best = INFINITY;
    int skip = 0;
    for (int b = 0; b <= most; b++) {
        double words = 0;
        for (int o = b; o < b + s.step; o++) words += count_choices(q, p, o, s.letters);
        if (words < best) best = words, skip = b;
    }
    return skip;
}

/* Shares k + 1 "errors + 1" out among the parts as evenly as possible, the
 * larger ones in front or at the `back`. Parts that may have more errors get
 * more letters, so all are about as rare. */
static void make_parts(const Query *q, int64_t k, int parts, bool back, Shape s, Part *p) {
    int64_t each = (k + 1) / parts, rest = (k + 1) % parts, at = 0;
    double total = 0, letters = 0, before = 0; /* letters: weighed, as `before`, those in front of `at` */
    for (int i = 0; i < parts; i++) {
        p[i].errors = (int32_t)(each + (back ? i >= parts - rest : i < rest) - 1);
        total += extra_letters(p[i].errors);
    }
    if (q->plain) letters = (double)q->m;
    else for (int64_t i = 0; i < q->m; i++) letters += weight(q, i);
    double base = (letters - total) / parts, end = 0;
    if (base < 1) base = letters / parts, total = 0;
    for (int i = 0; i < parts; i++) {
        p[i].start = (int32_t)at;
        end += base + (total > 0 ? extra_letters(p[i].errors) : 0);
        if (i == parts - 1) at = q->m;
        else if (q->plain) at = (int64_t)(end + .5);
        else /* an N between two parts goes to the first one, where it may be behind the word */
            while (at < q->m && before + weight(q, at) <= end + .5) before += weight(q, at++);
        p[i].len = (int32_t)(at - p[i].start);
        p[i].plain = q->plain || is_plain(q, &p[i]);
        p[i].skip = p[i].plain ? 0 : choose_skip(q, &p[i], s);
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
    if (errors == 1) return one;
    return errors == 2 ? .36 * one * one + one : (len == letters ? .05 : .092) * one * one * one;
}

/* The parts that belong together with each one; see seeds.h. */
typedef struct {
    Part pair[SEED_MAX_PARTS], block[SEED_MAX_PARTS];
} Groups;

static Part together(const Part *p, int from, int to) {
    Part g = {.start = p[from].start, .errors = -1};
    for (int i = from; i < to; i++) g.len += p[i].len, g.errors += p[i].errors + 1;
    return g;
}

static void make_groups(int64_t m, const Part *p, int parts, Groups *g) {
    for (int from = 0, to; from < parts; from = to) {
        to = parts - from <= 3 ? parts : from + 2;
        Part all = together(p, from, to);
        for (int i = from; i < to; i++) g->pair[i] = all;
    }
    int64_t each = m / ((m + SECTION - 1) / SECTION); /* letters per block if all are equal */
    for (int from = 0, to; from < parts; from = to) {
        int64_t len = 0;
        for (to = from; to < parts;) { /* one pair more, unless the block gets too long or is as good without it */
            int next = to + 1;
            while (next < parts && g->pair[next].start == g->pair[to].start) next++;
            if (to > from && (len + g->pair[to].len > SECTION || len + g->pair[to].len / 2 > each)) break;
            len += g->pair[to].len, to = next;
        }
        Part all = together(p, from, to);
        for (int i = from; i < to; i++) g->block[i] = all;
    }
}

/* Checking places of a part: a look at the letters next to it, for those that
 * pass a comparison of a block or the whole query, and then verify.c. */
static double check_time(const SeedCosts *c, const Query *q, int64_t k, const Part *p, const Part *pair, const Part *block) {
    int64_t next = min64(max64(p->start - pair->start, pair->start + pair->len - p->start - p->len), SECTION_LETTERS);
    int64_t errors_left = pair->errors - p->errors; /* most words have as many errors as their part may have */
    double passes = pair->errors <= SECTIONS_MOST_ERRORS && next > errors_left ? chance_of(next, errors_left) : 1;
    if (passes > .2) passes = 1;
    int64_t m = q->words == 1 ? q->m : min64(block->len, SECTION), errors = q->words == 1 ? k : block->errors;
    double rows = c->per_compare * (.25 + .75 * (double)(m + 2 * errors) / 29 * (m <= 32 ? 1 : 2));
    double exact = c->per_compare * .075 * (double)((q->m + 2 * k) * q->words);
    return c->per_place + passes * (rows + (q->words == 1 ? 0 : chance_of(m, errors) * exact));
}

/* Nanoseconds for comparing the rest of an exact part, which nearly always ends it. */
static const double PER_EXACT_PART = 30;

/* Parts that differ in nothing that matters for the costs. */
typedef struct {
    double count;
    int64_t len;
    int errors;
    double check; /* see check_time */
    const Part *part; /* the only one, or NULL */
    double words, listed; /* of one of them */
} Kind;

enum { FEW_PARTS = 8 };

/* The kinds of parts that a cut makes. Many parts are not made for that, which
 * would take longer than all the rest: then lengths are a little different. */
static int find_kinds(const Query *q, int64_t k, int parts, bool back, Shape s, const SeedCosts *c, Part p[SEED_MAX_PARTS], Kind *kind) {
    if (!c->rough || parts <= FEW_PARTS || !q->plain) {
        Groups g;
        make_parts(q, k, parts, back, s, p);
        make_groups(q->m, p, parts, &g);
        for (int i = 0; i < parts; i++)
            kind[i] = (Kind){1, p[i].len, p[i].errors, check_time(c, q, k, &p[i], &g.pair[i], &g.block[i]), &p[i], 0, 0};
        return parts;
    }
    int64_t errors = (k + 1) / parts, more = (k + 1) % parts; /* so many parts have one error more than the others */
    double each = (double)q->m / parts, units = (double)(k + 1) / parts, extra = (extra_letters(errors) - extra_letters(errors - 1));
    int64_t in_block = q->m / ((q->m + SECTION - 1) / SECTION);
    Part one = {.len = (int32_t)each, .errors = (int32_t)(units + .5) - 1}, pair = {.len = (int32_t)(2 * each), .errors = (int32_t)(2 * units + .5) - 1};
    Part block = {.len = (int32_t)in_block, .errors = (int32_t)(units * (double)in_block / each) - 1};
    double check = check_time(c, q, k, &one, &pair, &block);
    int kinds = 0;
    for (int i = 0; i < 2; i++) {
        double count = (double)(i ? more : parts - more), len = each + (i ? extra * (double)(parts - more) : -extra * (double)more) / parts;
        if (!count) continue;
        double longer = len - floor(len);
        kind[kinds++] = (Kind){count * (1 - longer), (int64_t)len, (int)errors - 1 + i, check, NULL, 0, 0};
        kind[kinds++] = (Kind){count * longer, (int64_t)len + 1, (int)errors - 1 + i, check, NULL, 0, 0};
    }
    return kinds;
}

/* The time for one cut, INFINITY if it takes `limit` or longer or is impossible. */
static double cut_time(const Query *q, int64_t k, int parts, bool back, int least, Shape s, const SeedCosts *c, double limit, Cut *cut) {
    Part p[SEED_MAX_PARTS];
    Kind kind[SEED_MAX_PARTS];
    int letters = s.letters, step = s.step, kinds = find_kinds(q, k, parts, back, s, c, p, kind);
    double found = c->positions / pow4(letters); /* of one word, by chance */
    double listed = 0, words = 0, sure = 0, check = 0; /* words: as if all had full length */
    for (int i = 0; i < kinds && listed * c->per_word < limit; i++) {
        const Kind *now = &kind[i];
        if (now->count < 1e-6) continue;
        if (now->len < least || (now->errors && step + letters + now->errors > 60)) return INFINITY;
        double mine = 0, mine_listed = 0;
        if (i && (!now->part || (now->part->plain && now[-1].part->plain)) && now->len == now[-1].len && now->errors == now[-1].errors) {
            mine = kind[i - 1].words, mine_listed = kind[i - 1].listed;
        } else {
            int skip = now->part ? now->part->skip : 0;
            for (int o = skip; o < skip + step && listed + mine_listed < 1e6; o++) {
                double tail, n = count_words(letters, now->len - o, now->errors, &tail);
                if (now->part && !now->part->plain) n *= count_choices(q, now->part, o, letters);
                mine += n * tail;
                mine_listed += s.open ? n : n * tail;
            }
        }
        kind[i].words = mine, kind[i].listed = mine_listed;
        words += mine * now->count;
        listed += mine_listed * now->count;
        /* further letters of an exact part are compared before the real check */
        double extra = !now->errors && (!now->part || now->part->plain) ? mine * (1 - 1 / pow4(max64(0, min64(now->len, SEED_MOST_EXACT) - letters))) : 0;
        sure += extra * now->count;
        check += (mine - extra) * now->count * now->check;
    }
    if (!(listed < 1e6 && listed * c->per_word < limit)) return INFINITY;
    double time = listed * c->per_word + found * (check + sure * PER_EXACT_PART);
    if (time >= limit) return INFINITY;
    *cut = (Cut){parts, back, listed, words / pow4(letters), check / fmax(words - sure, 1e-9)};
    return time;
}

Cut seeds_cut(const Query *q, int64_t k, Shape s, const SeedCosts *c, double limit, double *cost) {
    int letters = s.letters, step = s.step;
    Cut best = {0};
    *cost = limit;
    /* a shorter part would give too many words, or too many places for them */
    int least = s.open ? (letters < 6 ? letters : 6) + step - 1 : (letters > 4 ? letters - 4 : 0) + step;
    int64_t most = min64(min64(k + 1, SEED_MAX_PARTS), q->m / least);
    int64_t fewest = (k + 1 + SEED_MAX_ERRORS) / (SEED_MAX_ERRORS + 1), half = (k + 2) / 2, third = (k + 3) / 3;
    for (int64_t parts = most; parts >= fewest; parts--) {
        /* the best are as many as possible, or those that all have 1, 2 or 3 errors */
        if (parts < most - 3 && parts > fewest + 1 && (parts < half - 1 || parts > half + 1) && (parts < third - 1 || parts > third + 1)) continue;
        for (int back = 0; back <= (!q->plain && (k + 1) % parts); back++) { /* for plain queries both are the same */
            double time = cut_time(q, k, (int)parts, back, least, s, c, *cost, &best);
            if (time < *cost) *cost = time;
        }
    }
    if (!best.parts) *cost = INFINITY;
    return best;
}

Cut seeds_cut_again(Cuts *last, const Query *q, int64_t k, Shape s, const SeedCosts *c, double limit, double *cost) {
    for (int i = 0; i < 2; i++)
        if (last->q[i] && seeds_alike(last->q[i], q)) return *cost = last->cost[i], last->cut[i];
    int i = last->next;
    last->next = !i;
    last->q[i] = q;
    last->cut[i] = seeds_cut(q, k, s, c, limit, cost);
    last->cost[i] = *cost;
    return last->cut[i];
}

/* --- listing -------------------------------------------------------------- */
typedef struct {
    Seeds *out;
    SeedRef ref; /* the same for all but for letters and errors */
    const uint8_t *set; /* of the part */
    const uint8_t *packed; /* the same letters if there is only one in each set, else NULL */
    int64_t at;            /* where the part begins in there */
    uint64_t match[4];  /* bit i: letter i of the part matches */
    uint64_t end;       /* the bit behind the last letter: everything goes from there on */
    int len;            /* letters of the part, at most 62 */
    int errors, letters;
    bool open; /* see Shape */
} Lister;

static void add_seed(Lister *l, uint32_t word, int letters, int errors) {
    if (l->out->count == l->out->cap) l->out->s = grow(l->out->s, &l->out->cap, l->out->count + 1, sizeof(Seed));
    Seed *s = &l->out->s[l->out->count++];
    *s = (Seed){word, l->ref};
    s->ref.letters = letters & 31;
    s->ref.errors = errors & 3;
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
    add_seed(l, word, depth, l->errors);
}

/* The same if it may stand before any of the letters in `state`. */
static void follow_all(Lister *l, uint64_t state, int depth, uint32_t word) {
    if (!(state & (state - 1))) {
        follow(l, __builtin_ctzll(state), depth, word);
        return;
    }
    if (depth == l->letters || (l->open && (state & l->end))) {
        add_seed(l, word, depth, l->errors);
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
    int least = 0;
    while (least < l->errors && !state[least]) least++;
    if (depth == l->letters) {
        add_seed(l, word, depth, least);
        return;
    }
    if (least == l->errors) { /* all are used up */
        follow_all(l, state[l->errors], depth, word);
        return;
    }
    uint64_t any = 0;
    for (int d = least; d <= l->errors; d++) any |= state[d];
    if (l->open && (any & l->end)) { /* through the part: every letter fits from here on */
        add_seed(l, word, depth, least);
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

static void list_part(Seeds *out, const Query *q, const Part *p, int64_t number, Shape s) {
    int letters = s.letters;
    for (int o = p->skip; o < p->skip + s.step; o++) {
        Lister l = {.out = out, .errors = p->errors, .letters = letters, .open = s.open};
        l.ref.part = (uint32_t)number & (SEEDS_MOST_PARTS - 1), l.ref.offset = (uint32_t)o & 63;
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
        extend(&l, state, 0, 0);
    }
}

/* The letters of a block, at most 64: if there are more, those next to the part, on the longer side. */
static Block make_block(const Query *q, const Part *p, const Part *block) {
    int64_t end = block->start + block->len, m = min64(block->len, SECTION), from = block->start;
    if (block->len > m) from = end - p->start - p->len >= p->start - from ? min64(p->start + p->len, end - m) : max64(p->start - m, from);
    Block b = {{.m = m}, (int32_t)from, block->errors};
    int shift = (int)(from % 64);
    for (int code = 0; code < 4; code++) {
        const uint64_t *eq = q->eq + code * q->words + from / 64;
        uint64_t letters = eq[0] >> shift | (from % 64 + m > 64 ? eq[1] << (64 - shift) : 0);
        b.rows.high[code] = m == 64 ? letters : letters << (64 - m) | ((1ull << (64 - m)) - 1);
    }
    return b;
}

void seeds_list(Seeds *out, const Query *q, uint32_t index, int64_t k, Cut cut, Shape s) {
    Part p[SEED_MAX_PARTS];
    Groups groups;
    make_parts(q, k, cut.parts, cut.back, s, p);
    make_groups(q->m, p, cut.parts, &groups);
    int64_t first = out->parts, parts = out->parts += cut.parts;
    out->section = grow(out->section, &out->section_cap, parts, sizeof *out->section);
    out->part = grow(out->part, &out->part_cap, parts, sizeof *out->part);
    if (q->words > 1) out->block = grow(out->block, &out->block_cap, parts, sizeof *out->block);
    for (int i = 0; i < cut.parts; i++) {
        const Part *pair = &groups.pair[i];
        Section *section = &out->section[first + i];
        /* a longer exact part says enough, and its section may be far away */
        *section = (Section){0};
        if (p[i].errors || p[i].len <= SEED_MAX_LETTERS)
            *section = section_make(q, p[i].start, p[i].start + p[i].len, p[i].errors, pair->start, pair->start + pair->len, pair->errors);
        section->query = index & 0x7fff;
        section->exact = !p[i].errors && p[i].plain;
        section->from -= p[i].start;
        out->part[first + i] = (PartInfo){
            .start = p[i].start,
            .exact = !p[i].errors && p[i].plain ? p[i].len : 0,
            /* no letters before the first part, so no errors there either; the same behind the last one */
            .before = (uint8_t)(p[i].start ? ALL_ERRORS : p[i].errors),
            .after = (uint8_t)(p[i].start + p[i].len < q->m ? ALL_ERRORS : p[i].errors),
        };
        if (q->words > 1) out->block[first + i] = make_block(q, &p[i], &groups.block[i]);
        list_part(out, q, &p[i], first + i, s);
    }
}

void seeds_free(Seeds *s) {
    xfree(s->s);
    xfree(s->section);
    xfree(s->part);
    xfree(s->block);
    *s = (Seeds){0};
}
