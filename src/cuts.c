/* See cuts.h. */
#include "cuts.h"
#include "sections.h"
#include "util.h"
#include <math.h>
#include <stdlib.h>

static double pow4(int64_t n) { return (double)(1ull << (2 * n)); }

/* How many letters more a part with so many errors gets. */
static double extra_letters(int64_t errors) { return errors <= 0 ? 0 : errors == 1 ? 3 : errors == 2 ? 5.5 : 7.5; }

double letter_weight(const Query *q, int64_t i) {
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

/* The same for a part of this query and an offset that may be negative. */
static double words_at(const Query *q, const Part *p, int offset, int letters, double *tail) {
    int before = offset < 0 ? -offset : 0;
    double n = pow4(before) * count_words(letters - before, p->len - offset - before, p->errors, tail);
    return p->plain ? n : n * count_choices(q, p, offset + before, letters - before);
}

/* The same for open words: where they lead to few places without being too many. At least one letter of the
 * part has to be there without an error: else a word could have no letters, or stand where the genome has only N. */
static int choose_skip_open(const Query *q, const Part *p, Shape s) {
    double cost[2 * SEED_MAX_STEP], best = INFINITY;
    int skip = 0, first = 1 - s.step;
    for (int i = 0; i < 2 * s.step - 1; i++) {
        double tail, n = words_at(q, p, first + i, s.letters, &tail);
        cost[i] = first + i + p->errors < p->len ? n * (1 + tail * s.place) : INFINITY;
    }
    for (int i = 0; i < s.step; i++) {
        double all = 0;
        for (int j = 0; j < s.step; j++) all += cost[i + j];
        if (all < best) best = all, skip = first + i;
    }
    return skip;
}

/* The same for words filled up with any letters, and a part without letters like N. At some offsets word and part
 * lie one inside the other. Each further one, on either side, leaves one letter less that says something, so they
 * are shared out evenly. */
static int choose_skip_plain(int64_t len, Shape s) {
    int64_t first = min64(len - s.letters, 0), best = llabs(len - s.letters) + 1;
    int64_t skip = first < 0 && s.step <= best ? 1 - s.step : first - max64(s.step - best, 0) / 2;
    return (int)max64(skip, 1 - s.letters); /* at least one letter of the part */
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

/* Shares k + 1 "errors + 1" out among parts of the letters [from, to) as evenly as possible, the
 * larger ones in front or at the `back`. Parts that may have more errors get
 * more letters, so all are about as rare. */
static void cut_region(const Query *q, int64_t from, int64_t to, int64_t k, int parts, bool back, Shape s, Part *p) {
    int64_t each = (k + 1) / parts, rest = (k + 1) % parts, at = from;
    double total = 0, letters = 0, before = 0; /* letters: weighed, as `before`, those in front of `at` */
    for (int i = 0; i < parts; i++) {
        p[i].errors = (int32_t)(each + (back ? i >= parts - rest : i < rest) - 1);
        total += extra_letters(p[i].errors);
    }
    if (q->plain) letters = (double)(to - from);
    else for (int64_t i = from; i < to; i++) letters += letter_weight(q, i);
    double base = (letters - total) / parts, end = 0;
    if (base < 1) base = letters / parts, total = 0;
    for (int i = 0; i < parts; i++) {
        p[i] = (Part){.start = (int32_t)at, .errors = p[i].errors};
        end += base + (total > 0 ? extra_letters(p[i].errors) : 0);
        if (i == parts - 1) at = to;
        else if (q->plain) at = from + (int64_t)(end + .5);
        else /* an N between two parts goes to the first one, where it may be behind the word */
            while (at < to && before + letter_weight(q, at) <= end + .5) before += letter_weight(q, at++);
        p[i].len = (int32_t)(at - p[i].start);
        p[i].plain = q->plain || is_plain(q, &p[i]);
        if (s.open && i && p[i].plain && p[i - 1].plain && p[i].len == p[i - 1].len && p[i].errors == p[i - 1].errors) p[i].skip = p[i - 1].skip;
        else p[i].skip = s.open ? choose_skip_open(q, &p[i], s) : p[i].plain ? choose_skip_plain(p[i].len, s) : choose_skip(q, &p[i], s);
    }
}

/* All parts of a cut. An anchored one is the first or the last, next to it the others with the errors that are left. */
void cut_parts(const Query *q, int64_t k, const Cut *cut, Shape s, Part *p) {
    if (cut->exact_only) {
        int64_t len = anchor_letters(q), from = q->anchor.right ? q->m - len : 0;
        cut_region(q, from, from + len, 0, 1, false, s, p);
        return;
    }
    if (!cut->anchor_letters) {
        cut_region(q, 0, q->m, k, cut->parts, cut->back, s, p);
        return;
    }
    bool right = q->anchor.right;
    int64_t len = anchor_letters(q) + cut->anchor_letters, others = cut->parts - 1, left = k - cut->anchor_errors - 1;
    Part *a = right ? p + others : p;
    if (others) cut_region(q, right ? 0 : len, right ? q->m - len : q->m, left, (int)others, cut->back, s, right ? p : p + 1);
    *a = (Part){.start = (int32_t)(right ? q->m - len : 0), .len = (int32_t)len, .errors = cut->anchor_errors, .anchored = true};
    a->skip = (int32_t)(right ? cut->anchor_letters - s.anchored : anchor_letters(q));
    a->plain = is_plain(q, a);
}

static Part together(const Part *p, int from, int to) {
    Part g = {.start = p[from].start, .errors = -1};
    for (int i = from; i < to; i++) g.len += p[i].len, g.errors += p[i].errors + 1;
    return g;
}

void cut_groups(const Query *q, int64_t k, const Cut *cut, const Part *p, Groups *g) {
    const int64_t m = q->m;
    const int parts = cut->parts;
    if (cut->exact_only) { /* all errors may be anywhere else */
        g->pair[0] = g->block[0] = (Part){.len = (int32_t)m, .errors = (int32_t)k};
        return;
    }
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
static int find_kinds(const Query *q, int64_t k, const Cut *cut, Shape s, const SeedCosts *c, Part p[SEED_MAX_PARTS], Kind *kind) {
    const int parts = cut->parts;
    if (!c->rough || parts <= FEW_PARTS || !q->plain || cut->anchor_letters) {
        Groups g;
        cut_parts(q, k, cut, s, p);
        cut_groups(q, k, cut, p, &g);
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
static double cut_time(const Query *q, int64_t k, Cut try, int least, Shape s, const SeedCosts *c, double limit, Cut *cut) {
    Part p[SEED_MAX_PARTS];
    Kind kind[SEED_MAX_PARTS];
    int letters = s.letters, step = s.step, kinds = find_kinds(q, k, &try, s, c, p, kind);
    double found = c->positions / pow4(letters); /* of one word, by chance */
    double anchored = 0; /* the time for the words next to anchors */
    double listed = 0, words = 0, sure = 0, check = 0; /* words: as if all had full length */
    for (int i = 0; i < kinds && listed * c->per_word < limit; i++) {
        const Kind *now = &kind[i];
        if (now->count < 1e-6) continue;
        if (now->part && now->part->anchored) {
            double tail, n = count_words(s.anchored, try.anchor_letters, now->errors, &tail) * count_choices(q, now->part, now->part->skip, s.anchored);
            try.anchor_words = n;
            anchored = n * (c->per_word + c->anchors[q->anchor.right] / pow4(s.anchored) * now->check);
            if (n > 1e6 || anchored >= limit) return INFINITY;
            continue;
        }
        if (now->len < least || (now->errors && step + letters + now->errors > 60)) return INFINITY;
        const int skip = now->part ? now->part->skip : choose_skip_plain(now->len, s);
        if (skip + step - 1 + now->errors >= now->len) return INFINITY; /* some words would hold nothing of the part */
        double mine = 0, mine_listed = 0;
        if (i && (!now->part || (now->part->plain && now[-1].part->plain && !now[-1].part->anchored)) && now->len == now[-1].len && now->errors == now[-1].errors) {
            mine = kind[i - 1].words, mine_listed = kind[i - 1].listed;
        } else {
            const Part *part = now->part ? now->part : &(Part){.len = (int32_t)now->len, .errors = now->errors, .plain = true};
            for (int o = skip, same; o < skip + step && listed + mine_listed < 1e6; o += same) {
                /* as long as further letters of the part follow behind the word, all offsets give the same number */
                same = part->plain && o >= 0 ? (int)max64(min64(skip + step, now->len - letters) - o, 1) : 1;
                double tail, n = same * words_at(q, part, o, letters, &tail);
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
    double time = listed * c->per_word + found * (check + sure * PER_EXACT_PART) + anchored;
    if (time >= limit) return INFINITY;
    try.words = listed, try.chance = words / pow4(letters), try.check = check / fmax(words - sure, 1e-9);
    *cut = try;
    return time;
}

/* At least so many words a part of a plain query with so many errors gives at one offset. If words are filled up with any letters,
 * one that reaches beyond its part has fewer letters with errors, but four times as many ends. Open words hold more
 * letters of their part than it may have errors (choose_skip_open). */
static double fewest_of_part(int64_t errors, Shape s) {
    const int letters = s.open ? (int)min64(s.letters, errors + 1) : s.letters;
    double tail;
    return count_words(letters, letters + 1, (int)errors, &tail);
}

/* The same for all parts and offsets, if k + 1 units are shared out. More parts always need fewer words. */
static double fewest_words(int64_t k, int64_t parts, Shape s) {
    const int64_t each = (k + 1) / parts, more = (k + 1) % parts;
    return s.step * ((double)(parts - more) * fewest_of_part(each - 1, s) + (more ? (double)more * fewest_of_part(each, s) : 0));
}

/* Tries all numbers of parts for `m` letters with up to k errors; `rest` is k without those of an anchored part. */
static void try_parts(const Query *q, int64_t k, int64_t m, int64_t rest, Cut with, Shape s, const SeedCosts *c, double *cost, Cut *best) {
    int letters = s.letters, step = s.step;
    /* a shorter part would give too many words, or too many places for them */
    int least = s.open ? (letters < 6 ? letters : 6) : (letters > 4 ? letters - 4 : 0) + (step + 1) / 2;
    if (query_has_exact(q) && !with.anchor_letters && anchor_letters(q) >= least) {
        double time = cut_time(q, k, (Cut){.parts = 1, .exact_only = true}, least, s, c, *cost, best);
        if (time < *cost) *cost = time;
    }
    int64_t more = with.anchor_letters ? 1 : 0, most = min64(min64(rest + 1, SEED_MAX_PARTS - more), m / least);
    int64_t fewest = (rest + 1 + SEED_MAX_ERRORS) / (SEED_MAX_ERRORS + 1), half = (rest + 2) / 2, third = (rest + 3) / 3;
    const bool simple = q->plain && !with.anchor_letters;
    for (int64_t parts = most; parts >= fewest; parts--) {
        if (simple && fewest_words(rest, parts, s) * c->per_word >= *cost) return;
        /* the best are as many as possible, or those that all have 1, 2 or 3 errors */
        if (parts < most - 3 && parts > fewest + 1 && (parts < half - 1 || parts > half + 1) && (parts < third - 1 || parts > third + 1)) continue;
        for (int back = 0; back <= (!q->plain && (rest + 1) % parts); back++) { /* for plain queries both are the same */
            with.parts = (int)(parts + more), with.back = back;
            double time = cut_time(q, k, with, least, s, c, *cost, best);
            if (time < *cost) *cost = time;
        }
    }
}

Cut seeds_cut(const Query *q, int64_t k, Shape s, const SeedCosts *c, double limit, double *cost) {
    Cut best = {0};
    *cost = limit;
    if (!s.anchored) try_parts(q, k, q->m, k, (Cut){0}, s, c, cost, &best);
    int64_t exact = s.anchored ? anchor_letters(q) : 0, open = q->m - exact;
    for (int errors = 0; s.anchored && exact <= ANCHOR_MOST_LETTERS && errors <= min64(k, SEED_MAX_ERRORS); errors++) {
        Cut with = {.parts = 1, .anchor_letters = (int)min64(open, ANCHOR_MOST_LETTERS), .anchor_errors = errors};
        if (errors == k) { /* no other parts needed */
            if (s.letters || open < s.anchored) continue;
            double time = cut_time(q, k, with, 0, s, c, *cost, &best);
            if (time < *cost) *cost = time;
            continue;
        }
        for (int more = 0; s.letters && more < 4 && s.anchored + more < open; more++) {
            with.anchor_letters = s.anchored + more;
            try_parts(q, k, open - with.anchor_letters, k - errors - 1, with, s, c, cost, &best);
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
