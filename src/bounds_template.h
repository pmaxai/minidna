/* The tables of bounds.c for as many queries at once as a vector has bytes. Included once for every kind of vector, with
 * BYTES (the bytes of a vector), TARGET (what the functions are compiled for), LEAST(a, b) and NAME(x). */
typedef uint8_t NAME(Bytes) __attribute__((vector_size(BYTES), aligned(16))); /* larger ones on the stack: GCC bug 110027 */
#define Bytes NAME(Bytes)
#define Maker NAME(Maker)
TARGET ALWAYS_INLINE Bytes NAME(all)(int x) { return (Bytes){0} + (uint8_t)x; }

/* The queries, and the word whose table is being made. */
typedef struct {
    Plan plan;
    int rows, shortest; /* letters next to the exact ones, of the longest and the shortest query */
    Bytes differ[4][MOST_ROWS + 1]; /* `unit` where the query's letter is not this one; row 0 is above the first letter */
    Bytes stay[MOST_ROWS + 1];      /* for a letter of the text alone: nothing behind the end of the query */
    Bytes none[MOST_ROWS + 1];      /* NEVER where the query has no such row */
    uint8_t *table;
    Bytes column[BOUNDS_MOST_LETTERS + 1][MOST_ROWS + 1]; /* after so many letters of the word */
} Maker;

/* Rows that can still be reached with k errors when `at` letters of the text are done. */
TARGET ALWAYS_INLINE int NAME(first_row)(const Maker *m, int at) { return (int)max64(min64(at, m->shortest) - m->plan.k, 0); }
TARGET ALWAYS_INLINE int NAME(last_row)(const Maker *m, int at) { return (int)min64(at + m->plan.k + m->plan.slack, m->rows); }

/* What a query pays or gets back at a border in this row. One that has ended before it, when text is free, has nothing to get back. */
TARGET ALWAYS_INLINE Bytes NAME(price_in)(const Maker *m, Price p, int row, int at) {
    Bytes x = NAME(all)((int)min64(price(p, row - at, m->plan.slack), NEVER));
    return row < at ? x & (Bytes)(m->stay[row] != 0) : x;
}

TARGET static void NAME(finish_entry)(const Maker *m, uint32_t word) {
    const Bytes *row = m->column[m->plan.letters];
    int at = m->plan.from + m->plan.letters;
    Bytes best = NAME(all)(m->plan.limit + 1);
    for (int i = NAME(first_row)(m, at); i <= NAME(last_row)(m, at); i++) {
        Bytes off = m->plan.last ? NAME(all)(0) : NAME(price_in)(m, m->plan.after, i, at);
        best = LEAST(best, row[i] - LEAST(off, row[i]));
    }
    best += NAME(all)(m->plan.add);
    memcpy(m->table + (size_t)word * (size_t)m->plan.width, &best, sizeof best);
}

/* The distances after each letter of a word follow from those before it, and words that begin alike share them. */
TARGET static void NAME(next_letter)(Maker *m, int done, uint32_t word) {
    if (done == m->plan.letters) {
        NAME(finish_entry)(m, word);
        return;
    }
    const Bytes *row = m->column[done];
    Bytes *next = m->column[done + 1];
    int at = m->plan.from + done, first = NAME(first_row)(m, at + 1), last = NAME(last_row)(m, at + 1);
    int low = NAME(first_row)(m, at), high = NAME(last_row)(m, at);
    for (uint32_t letter = 0; letter < 4; letter++) {
        for (int i = first; i <= last; i++) {
            Bytes x = i <= high ? row[i] + m->stay[i] : NAME(all)(NEVER);
            if (i > low) x = LEAST(x, row[i - 1] + m->differ[letter][i]);
            if (i > first) x = LEAST(x, next[i - 1] + NAME(all)(m->plan.unit));
            next[i] = LEAST(x, NAME(all)(NEVER)) | m->none[i];
        }
        NAME(next_letter)(m, done + 1, word | letter << 2 * (m->plan.backwards ? m->plan.letters - 1 - done : done));
    }
}

/* For the word that `plan` describes, but the queries q[0..n), n <= BYTES. */
TARGET static void NAME(make_lanes)(const Plan *plan, uint8_t *table, const Query *const *q, int n) {
    void *memory = xmalloc(sizeof(Maker) + 64);
    Maker *m = (Maker *)(void *)((char *)memory + (64 - (uintptr_t)memory % 64));
    m->plan = *plan, m->table = table;
    int row_of[BYTES];
    m->rows = 0, m->shortest = MOST_ROWS;
    for (int i = 0; i < n; i++) {
        row_of[i] = (int)min64(open_letters(q[i]), MOST_ROWS);
        m->rows = (int)max64(m->rows, row_of[i]), m->shortest = (int)min64(m->shortest, row_of[i]);
    }
    for (int row = 0; row <= m->rows; row++) {
        uint8_t differ[4][BYTES] = {{0}}, stay[BYTES] = {0}, none[BYTES];
        memset(none, NEVER, sizeof none);
        for (int i = 0; i < n; i++) {
            if (row > row_of[i]) continue;
            int64_t at = m->plan.backwards ? q[i]->m - q[i]->exact_end - row : q[i]->exact_start + row - 1;
            for (int c = 0; row && c < 4; c++) differ[c][i] = q[i]->set[at] >> c & 1 ? 0 : (uint8_t)m->plan.unit;
            stay[i] = row == open_letters(q[i]) ? 0 : (uint8_t)m->plan.unit;
            none[i] = 0;
        }
        for (int c = 0; c < 4; c++) memcpy(&m->differ[c][row], differ[c], BYTES);
        memcpy(&m->stay[row], stay, BYTES), memcpy(&m->none[row], none, BYTES);
    }
    for (int i = NAME(first_row)(m, m->plan.from); i <= NAME(last_row)(m, m->plan.from); i++)
        m->column[0][i] = (m->plan.from ? NAME(price_in)(m, m->plan.before, i, m->plan.from) : NAME(all)((int)min64(max64(i - m->plan.slack, 0) * m->plan.unit, NEVER))) | m->none[i];
    NAME(next_letter)(m, 0, 0);
    xfree(memory);
}

#undef Bytes
#undef Maker
