/* See word_groups.h. */
#include "word_groups.h"
#include "util.h"
#include <string.h>

#define ALWAYS_INLINE static inline __attribute__((always_inline))

ALWAYS_INLINE Values values_of(const Seed *s, Fields f) {
    Values v = {0};
    uint32_t count = 1u << 2 * f.letters;
    for (int i = 0; i < f.fields; i++) {
        int known = s->letters - f.letters * i; /* letters of the word in this field */
        known = known < 0 ? 0 : known > f.letters ? f.letters : known;
        uint32_t next = 1u << 2 * known;
        for (uint32_t x = s->word >> 2 * f.letters * i & (next - 1); x < count; x += next) v.has[i] |= 1ull << x;
    }
    return v;
}

/* The share of random positions that fit to one value for every field. */
ALWAYS_INLINE double share(const Values *a, const Values *b, Fields f) {
    int64_t n = 1;
    for (int i = 0; i < f.fields; i++) n *= __builtin_popcountll(a->has[i] | b->has[i]);
    return (double)n / 16777216.;
}

/* Words that differ only in the last field pass together without letting
 * anything else pass. They were listed one after the other. */
ALWAYS_INLINE int64_t join_words(Values *v, const Seed *s, int64_t n, Fields f) {
    int64_t count = 0;
    int last = f.fields - 1;
    for (int64_t i = 0; i < n; i++) {
        Values now = values_of(&s[i], f);
        if (count && !memcmp(&v[count - 1], &now, (size_t)last * sizeof *now.has)) v[count - 1].has[last] |= now.has[last];
        else v[count++] = now;
    }
    return count;
}

/* Each word goes into the group that grows least. */
ALWAYS_INLINE double share_out(const Values *v, int64_t n, Values *group, int groups, Fields f) {
    double size[MOST_GROUPS] = {0}, all = 0;
    memset(group, 0, (size_t)groups * sizeof *group);
    for (int64_t i = 0; i < n; i++) {
        int best = 0;
        double least = 2;
        for (int g = 0; g < groups && least > 0; g++) {
            double more = share(&v[i], &group[g], f) - size[g];
            if (more < least) least = more, best = g;
        }
        size[best] += least;
        for (int b = 0; b < f.fields; b++) group[best].has[b] |= v[i].has[b];
    }
    for (int g = 0; g < groups; g++) all += size[g];
    return all < 1 ? all : 1;
}

ALWAYS_INLINE int choose_rounds(Values *best, const Seed *s, int64_t n, Fields f, LookCosts c, double *passes) {
    static const double PER_SHARE = 6; /* for comparing a word with a group */
    Values *v = xmalloc((size_t)n * sizeof *v), group[MOST_GROUPS];
    double time = 0;
    int chosen = 0;
    n = join_words(v, s, n, f);
    for (int rounds = 1; rounds <= MOST_ROUNDS; rounds *= 2) {
        double sharing = PER_SHARE * (double)n * GROUPS_PER_ROUND * rounds;
        if (chosen && (time - rounds * c.round) * c.positions < sharing) break;
        double p = share_out(v, n, group, GROUPS_PER_ROUND * rounds, f), t = rounds * c.round + p * c.passed;
        if (chosen && t >= time) continue;
        time = t, *passes = p, chosen = rounds;
        memcpy(best, group, sizeof *group * GROUPS_PER_ROUND * (size_t)rounds);
    }
    xfree(v);
    return chosen;
}

int words_share_out(Values group[MOST_GROUPS], const Seed *s, int64_t n, Fields f, LookCosts c, double *passes) {
    /* with the number of fields known, the compiler makes much faster loops */
    if (f.fields == 4) return choose_rounds(group, s, n, (Fields){4, 3}, c, passes);
    return choose_rounds(group, s, n, (Fields){6, 2}, c, passes);
}
