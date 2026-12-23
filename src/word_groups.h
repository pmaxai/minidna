/* Shares words of up to 12 letters out among groups, for filters that look at
 * a word in fields of 2 or 3 letters: per field, a table tells which groups
 * have a word with this value there. A place passes where one group is left
 * after all fields, so a group is good when its words are alike. */
#ifndef WORD_GROUPS_H
#define WORD_GROUPS_H
#include "seeds.h"

enum { GROUPS_PER_ROUND = 8, MOST_ROUNDS = 8, MOST_GROUPS = GROUPS_PER_ROUND * MOST_ROUNDS, MOST_FIELDS = 6 };

/* Which values each field may have in a set of words. */
typedef struct {
    uint64_t has[MOST_FIELDS];
} Values;

typedef struct {
    int fields, letters; /* 12 letters together */
} Fields;

/* Shares s[0..n) out among 8 groups per round; takes 1, 2, 4 or 8 rounds,
 * whatever costs least if a round takes `round` and a place that passes
 * `passed` nanoseconds. Returns the number of rounds; *passes gets the share
 * of positions that pass by chance. */
int words_share_out(Values group[MOST_GROUPS], const Seed *s, int64_t n, Fields f, double round, double passed, double *passes);
#endif
