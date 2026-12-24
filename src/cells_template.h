/* The inner loop of cells.c. Included once per vector width with VEC, LANES, NAME(x), TARGET and these operations defined:
 * LOAD, STORE, ALL, ADD (the largest number stays), MIN, CHANGED(diagonal, text, letter, price) (price added where text and letter have
 * no common bit), UP_TO(a, b) (a bit for each lane where a <= b).
 *
 * Row by row, so that all that belongs to a letter of the queries stays in registers. The cell on diagonal d of row i
 * has i + d - k letters of the text before it; from the row before it needs the same diagonal and the next one. */
TARGET static inline __attribute__((always_inline)) void NAME(rows)(Cells *c, int64_t m, int64_t band, bool exact) {
    const VEC never = ALL(NEVER);
    for (int64_t i = 0; i < m; i++) {
        const VEC letter = LOAD(c->letter[i]), one = ALL(ONE);
        const VEC other = exact ? LOAD(c->other[i]) : one, more = exact ? LOAD(c->more[i]) : one, fewer = exact ? LOAD(c->fewer[i]) : one;
        VEC diagonal = LOAD(c->row[0]), left = never;
        const CellRow *text = c->text + i;
        for (int64_t d = 0; d < band; d++) {
            const VEC above = LOAD(c->row[d + 1]), same = CHANGED(diagonal, LOAD(text[d]), letter, other);
            left = exact ? MIN(MIN(same, ADD(above, fewer)), ADD(left, more)) : MIN(same, ADD(MIN(above, left), one));
            STORE(c->row[d], left);
            diagonal = above;
        }
    }
}

TARGET static void NAME(run)(Cells *c, int64_t m, int64_t band, int64_t k) {
    const VEC never = ALL(NEVER), limit = ALL((int16_t)(k << CELLS_START_BITS | START));
    for (int64_t d = 0; d <= band; d++) STORE(c->row[d], d < k || d == band ? never : ALL((int16_t)(START - (d - k))));
    if (c->exact) NAME(rows)(c, m, band, true);
    else NAME(rows)(c, m, band, false);
    for (int64_t d = 0; d < band; d++)
        for (uint32_t hits = UP_TO(LOAD(c->row[d]), limit); hits; hits &= hits - 1) c->hits[__builtin_ctz(hits)][d / 64] |= 1ull << d % 64;
}
