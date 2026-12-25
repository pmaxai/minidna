/* See seeds.h. */
#include "seeds.h"
#include "genome.h"
#include "util.h"
#include <string.h>

/* What was listed from a state of the automaton (see `extend`) on: the same follows wherever it comes again. */
enum { MOST_TAILS = 24, NO_TAILS = 3 /* so few letters are listed faster than found again */ };
typedef struct {
    int count[SEED_MAX_LETTERS]; /* by letters of the word so far */
    struct {
        uint64_t state[SEED_MAX_ERRORS + 1];
        int64_t from, to; /* these seeds in the list */
    } tail[SEED_MAX_LETTERS][MOST_TAILS];
} Tails;

typedef struct {
    Seeds *out;
    Tails *tails; /* NULL: not used */
    SeedRef ref; /* the same for all but for letters and errors */
    const uint8_t *set; /* of the part */
    const uint8_t *packed; /* the same letters if there is only one in each set, else NULL */
    int64_t at;            /* where the part begins in there */
    uint64_t match[4];  /* bit i: letter i of the part matches */
    uint64_t exact;     /* bit i: letter i must match (SPEC.md, "Exact letters"), */
    uint64_t inside;    /* and the one before it, too: so nothing can stand between them */
    uint64_t end;       /* the bit behind the last letter: everything goes from there on */
    int len;            /* letters of the part, at most 62 */
    int errors, letters;
    bool open; /* see Shape */
    bool anchored; /* the letter before the part is an exact one: so an extra letter between them is an error of the part */
    bool reversed; /* the last letter of part and word come first */
} Lister;

static void add_seed(Lister *l, uint32_t word, int letters, int errors) {
    if (l->out->count == l->out->cap) l->out->s = grow(l->out->s, &l->out->cap, l->out->count + 1, sizeof(Seed));
    Seed *s = &l->out->s[l->out->count++];
    *s = (Seed){l->reversed ? genome_word_first_high(word, letters) : word, l->ref};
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

static void extend(Lister *l, const uint64_t *state, int depth, uint32_t word);

/* The same as `extend`, but if this state had come before, its seeds are copied with other first letters. With two or
 * three errors nearly all states come again and again, because all that counts is how many errors there were and how far the
 * letters are shifted. */
static void extend_or_copy(Lister *l, const uint64_t *state, int depth, uint32_t word) {
    Tails *t = l->tails;
    if (!t || depth > l->letters - NO_TAILS) {
        extend(l, state, depth, word);
        return;
    }
    const int known = t->count[depth];
    for (int i = 0; i < known; i++) {
        uint64_t other = 0;
        for (int d = 0; d <= l->errors; d++) other |= t->tail[depth][i].state[d] ^ state[d];
        if (other) continue;
        const int64_t from = t->tail[depth][i].from, n = t->tail[depth][i].to - from;
        const uint32_t low = (1u << 2 * depth) - 1;
        Seeds *out = l->out;
        out->s = grow(out->s, &out->cap, out->count + n, sizeof *out->s);
        const Seed *old = out->s + from;
        Seed *to = out->s + out->count;
        for (int64_t j = 0; j < n; j++) to[j] = (Seed){(old[j].word & ~low) | word, old[j].ref};
        out->count += n;
        return;
    }
    const int64_t from = l->out->count;
    extend(l, state, depth, word);
    if (known == MOST_TAILS) return;
    memcpy(t->tail[depth][known].state, state, (size_t)(l->errors + 1) * sizeof *state); /* nothing deeper has changed this depth's list */
    t->tail[depth][known].from = from, t->tail[depth][known].to = l->out->count;
    t->count[depth]++;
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
            if (d) next[d] |= (state[d - 1] & ~l->exact) << 1 | (state[d - 1] & ~l->inside & (l->anchored ? ~0ull : ~1ull)) | (next[d - 1] & ~l->exact) << 1;
            next[d] &= l->end * 2 - 1;
            alive |= next[d];
        }
        if (alive) extend_or_copy(l, next, depth + 1, word | c << (2 * depth));
    }
}

/* What the letters that l->set holds match. */
static void set_masks(Lister *l) {
    l->end = 1ull << l->len;
    for (int i = 0; l->errors && i < l->len; i++)
        for (int c = 0; c < 4; c++)
            if (l->set[i] >> c & 1) l->match[c] |= 1ull << i;
}

/* Which letters of the part that begins at letter `from` of the query must match. */
static void set_exact(Lister *l, const Query *q, int64_t from) {
    if (!query_has_exact(q)) return;
    for (int i = 0; i < l->len; i++)
        if (from + i < q->exact_start || from + i >= q->m - q->exact_end) l->exact |= 1ull << i;
    l->inside = l->exact & l->exact << 1;
}

/* The words next to an anchor, beginning with the letter there. */
static void list_anchored(Seeds *out, const Query *q, const Part *p, int64_t number, int letters) {
    uint8_t set[ANCHOR_MOST_LETTERS];
    bool right = q->anchor.right;
    int len = p->len - (int)anchor_letters(q);
    Lister l = {.out = out, .errors = p->errors, .letters = letters, .anchored = true, .reversed = right, .set = set, .len = len};
    l.ref.part = (uint32_t)number & (SEEDS_MOST_PARTS - 1), l.ref.offset = (uint32_t)p->skip & 63;
    for (int i = 0; i < len; i++) set[i] = q->set[right ? p->start + len - 1 - i : p->start + p->len - len + i];
    set_masks(&l);
    uint64_t state[SEED_MAX_ERRORS + 1] = {0};
    for (int d = 0; d <= p->errors; d++) state[d] = (2ull << d) - 1; /* so many letters may be missing */
    extend(&l, state, 0, 0);
}

/* Up to how many letters before the part its words begin. */
static int ahead_of(const Part *p) { return p->skip < 0 ? -p->skip : 0; }

/* The words that begin at offset o of the part, with any errors that it may have. */
static void list_offset(Seeds *out, const Query *q, const Part *p, SeedRef ref, int o, Shape s, Tails *tails) {
    Lister l = {.out = out, .tails = tails, .ref = ref, .errors = p->errors, .letters = s.letters, .open = s.open};
    int before = o < 0 ? -o : 0; /* letters of the word that stand before the part */
    /* without errors only the letters from the offset on are needed */
    int inside = o + before, from = p->errors ? 0 : (int)min64(inside, p->len), len = (int)min64(p->len - from, 62);
    l.set = q->set + p->start + from;
    l.packed = q->plain ? q->packed : NULL;
    l.at = p->start + from;
    l.len = len;
    set_masks(&l);
    set_exact(&l, q, p->start + from);
    uint64_t state[SEED_MAX_ERRORS + 1] = {0};
    for (int d = 0; d <= p->errors; d++)
        for (int i = (int)max64(inside - from - d, 0); i <= min64(inside - from + d, len); i++)
            if (i || inside == from) state[d] |= 1ull << i;
    if (tails) memset(tails->count, 0, sizeof tails->count);
    for (uint32_t any = 0; any < 1u << 2 * before; any++) extend_or_copy(&l, state, before, any);
}

/* The same words, but five times as fast, for one error and words inside of the part: the letters themselves, then with one of
 * them changed, missing or followed by an extra one. Most words of most searches are of this kind. */
static bool one_error_fits(const Query *q, const Part *p, int o, Shape s) {
    return p->errors == 1 && q->plain && !query_has_exact(q) && !s.open && s.letters > 1 && o >= 0 && o + s.letters <= p->len;
}

/* Whether word and w differ in more than one letter; else it is listed already. */
static inline bool is_new(uint32_t word, uint32_t w) {
    uint32_t other = word ^ w;
    other = (other | other >> 1) & 0x55555555u;
    return (other & (other - 1)) != 0;
}

static void list_one_error(Seeds *out, const Query *q, const Part *p, SeedRef ref, int o, Shape s) {
    const int n = s.letters;
    const uint32_t mask = n == 16 ? ~0u : (1u << 2 * n) - 1;
    const uint64_t text = genome_letters29(q->packed, p->start + o);
    const uint32_t word = (uint32_t)text & mask;
    out->s = grow(out->s, &out->cap, out->count + 1 + 3 * n + 4 * n + 4 * n + 1, sizeof(Seed));
    Seed *to = out->s + out->count;
    ref.letters = n & 31, ref.errors = 0;
    *to++ = (Seed){word, ref};
    ref.errors = 1;
    for (int i = 0; i < n; i++)
        for (uint32_t c = 1; c < 4; c++) *to++ = (Seed){word ^ c << 2 * i, ref};
#define LETTER(x, i) ((uint32_t)((x) >> 2 * (i)) & 3)
    /* No branches on the letters, which can't be guessed. An extra letter like the one before it is the same as one further
     * in front, so only the first of those counts; before the part's first letter none is needed (see extend). */
    const int first = o ? 0 : 1;
    for (int i = first; i < n; i++) {
        const uint32_t low = word & ((1u << 2 * i) - 1), high = (word ^ low) << 2, before = i > first ? LETTER(word, i - 1) : 4;
        for (uint32_t c = 0; c < 4; c++) {
            const uint32_t w = (low | c << 2 * i | high) & mask;
            *to = (Seed){w, ref};
            to += is_new(word, w) & (c != before);
        }
    }
    /* If a letter is missing, the one behind the word gets into it: at the end of the part any. */
    const bool any = o + n == p->len;
    for (uint32_t c = 0; c < (any ? 4 : 1); c++) {
        const uint64_t longer = any ? word | (uint64_t)c << 2 * n : text & ((1ull << (2 * n + 2)) - 1);
        bool twos = true; /* from letter i on, each one is like the last but one: then an extra letter gives the same word */
        for (int i = n - 1; i >= 0; i--) {
            const uint32_t low = word & ((1u << 2 * i) - 1), w = low | ((uint32_t)(longer >> 2) & mask & ~((1u << 2 * i) - 1));
            if (i + 1 < n) twos &= LETTER(longer, i + 2) == LETTER(longer, i);
            *to = (Seed){w, ref};
            to += is_new(word, w) & (LETTER(longer, i) != LETTER(longer, i + 1)) & !(twos & (i > 0 || o));
        }
    }
#undef LETTER
    out->count = to - out->s;
}

/* Without errors there is one word at each offset inside of the part. */
static bool one_word_fits(const Query *q, const Part *p, int o, Shape s) { return !p->errors && q->plain && o >= 0 && o + s.letters <= p->len; }

static void list_one_word(Seeds *out, const Query *q, const Part *p, SeedRef ref, int o, Shape s) {
    ref.letters = s.letters & 31;
    out->s = grow(out->s, &out->cap, out->count + 1, sizeof *out->s);
    out->s[out->count++] = (Seed){(uint32_t)(genome_letters29(q->packed, p->start + o) & ((1ull << 2 * s.letters) - 1)), ref};
}

static void list_part(Seeds *out, const Query *q, const Part *p, int64_t number, Shape s) {
    Tails tails;
    for (int o = p->skip; o < p->skip + s.step; o++) {
        const SeedRef ref = {.part = (uint32_t)number & (SEEDS_MOST_PARTS - 1), .offset = (uint32_t)(o + ahead_of(p)) & 63};
        if (one_word_fits(q, p, o, s)) list_one_word(out, q, p, ref, o, s);
        else if (one_error_fits(q, p, o, s)) list_one_error(out, q, p, ref, o, s);
        else list_offset(out, q, p, ref, o, s, p->errors > 1 ? &tails : NULL);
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

/* Room for so many parts and words more, at once instead of bit by bit. */
static void reserve(Seeds *out, int64_t parts, double words, bool blocks) {
    parts += out->parts;
    out->s = grow(out->s, &out->cap, out->count + (int64_t)words, sizeof *out->s);
    out->section = grow(out->section, &out->section_cap, parts, sizeof *out->section);
    out->part = grow(out->part, &out->part_cap, parts, sizeof *out->part);
    if (blocks) out->block = grow(out->block, &out->block_cap, parts, sizeof *out->block);
}

static void reserve_for(Seeds *out, const Query *q, const Cut *cut, int64_t from, int64_t to) {
    int64_t parts = 0, words = 1;
    double listed = 0;
    for (int64_t i = from; i < to; i++) {
        parts += cut[i].parts, listed += cut[i].words;
        if (cut[i].parts) words = max64(words, q[i].words);
    }
    if (parts) reserve(out, parts, listed, words > 1);
}

void seeds_list(Seeds *out, Seeds *anchored, const Query *q, uint32_t index, int64_t k, Cut cut, Shape s) {
    Part p[SEED_MAX_PARTS];
    Groups groups;
    cut_parts(q, k, &cut, s, p);
    cut_groups(q, k, &cut, p, &groups);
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
        /* words that hold the whole part, at every offset, leave nothing of it to compare */
        const bool whole = !p[i].anchored && p[i].skip + s.step <= 1 && p[i].skip + s.letters >= p[i].len;
        section->exact = !p[i].errors && p[i].plain && !whole;
        section->from -= p[i].start - ahead_of(&p[i]);
        out->part[first + i] = (PartInfo){
            .start = p[i].start - ahead_of(&p[i]),
            .ahead = (uint8_t)ahead_of(&p[i]),
            .exact = !p[i].errors && p[i].plain ? p[i].len : 0,
            /* no letters before the first part, so no errors there either; the same behind the last one */
            .before = (uint8_t)(p[i].start ? ALL_ERRORS : p[i].errors),
            .after = (uint8_t)(p[i].start + p[i].len < q->m ? ALL_ERRORS : p[i].errors),
        };
        if (q->words > 1) out->block[first + i] = make_block(q, &p[i], &groups.block[i]);
        if (p[i].anchored) list_anchored(&anchored[q->anchor.right], q, &p[i], first + i, s.anchored);
        else list_part(out, q, &p[i], first + i, s);
    }
}

/* --- on several threads --------------------------------------------------- */
typedef struct {
    Seeds list[3]; /* the words anywhere, and those next to anchors on both sides */
    int64_t at[3]; /* where they go */
} Share;

typedef struct {
    const Query *q;
    const Cut *cut;
    int64_t from, to, k;
    Shape shape;
    int64_t shares;
    Share *share;
    Seeds *out[3];
} Job;

static void list_share(void *ctx, int64_t task, int worker) {
    (void)worker;
    const Job *j = ctx;
    Seeds *list = j->share[task].list;
    int64_t n = j->to - j->from, begin = j->from + n * task / j->shares, end = j->from + n * (task + 1) / j->shares;
    reserve_for(list, j->q, j->cut, begin, end);
    for (int64_t i = begin; i < end; i++)
        if (j->cut[i].parts) seeds_list(&list[0], &list[1], &j->q[i], (uint32_t)i, j->k, j->cut[i], j->shape);
}

/* Copies the words of a share to their place; its parts got other numbers. */
static void join_share(void *ctx, int64_t task, int worker) {
    (void)worker;
    const Job *j = ctx;
    Share *share = &j->share[task];
    for (int l = 0; l < 3; l++) {
        const Seeds *from = &share->list[l];
        Seed *to = j->out[l]->s + share->at[l];
        for (int64_t i = 0; i < from->count; i++) {
            to[i] = from->s[i];
            to[i].ref.part = (to[i].ref.part + (uint32_t)share->list[0].parts) & (SEEDS_MOST_PARTS - 1);
        }
        xfree(from->s);
    }
}

void seeds_list_all(Seeds *out, Seeds *anchored, const Query *q, const Cut *cut, int64_t from, int64_t to, int64_t k, Shape s, int threads) {
    enum { WORTH = 20000 /* words, which take about 0.4 ms */ };
    double words = 0;
    for (int64_t i = from; i < to; i++) words += cut[i].words + cut[i].anchor_words;
    if (threads < 2 || words < WORTH || to - from < 2) {
        reserve_for(out, q, cut, from, to);
        for (int64_t i = from; i < to; i++)
            if (cut[i].parts) seeds_list(out, anchored, &q[i], (uint32_t)i, k, cut[i], s);
        return;
    }
    Job j = {.q = q, .cut = cut, .from = from, .to = to, .k = k, .shape = s, .shares = min64(threads * 4, to - from), .out = {out, &anchored[0], &anchored[1]}};
    j.share = xcalloc((size_t)j.shares, sizeof *j.share);
    run_tasks(threads, j.shares, list_share, &j);
    for (int64_t t = 0; t < j.shares; t++) {
        Seeds *part = &j.share[t].list[0];
        const int64_t first = out->parts, parts = out->parts += part->parts;
        out->section = grow(out->section, &out->section_cap, parts, sizeof *out->section);
        out->part = grow(out->part, &out->part_cap, parts, sizeof *out->part);
        if (part->parts) {
            memcpy(out->section + first, part->section, (size_t)part->parts * sizeof *part->section);
            memcpy(out->part + first, part->part, (size_t)part->parts * sizeof *part->part);
        }
        if (part->block) {
            out->block = grow(out->block, &out->block_cap, parts, sizeof *out->block);
            memcpy(out->block + first, part->block, (size_t)min64(part->parts, part->block_cap) * sizeof *part->block);
        }
        xfree(part->section), xfree(part->part), xfree(part->block);
        part->parts = first; /* from now on: by how much its numbers grow */
        for (int l = 0; l < 3; l++) j.share[t].at[l] = j.out[l]->count, j.out[l]->count += j.share[t].list[l].count;
    }
    for (int l = 0; l < 3; l++) j.out[l]->s = grow(j.out[l]->s, &j.out[l]->cap, j.out[l]->count, sizeof(Seed));
    run_tasks(threads, j.shares, join_share, &j);
    xfree(j.share);
}

void seeds_free(Seeds *s) {
    xfree(s->s);
    xfree(s->section);
    xfree(s->part);
    xfree(s->block);
    *s = (Seeds){0};
}
