/* The inner loop of cells.c. Included once per vector width with VEC, LANES, NAME(x), TARGET and these operations defined:
 * LOAD, STORE, ALL, ADD (the largest number stays), MIN, CHANGED(diagonal, text, letter, price) (price added where text and letter have
 * no common bit), UP_TO(a, b) (a bit for each lane where a <= b). */
TARGET static void NAME(run)(Cells *c, int64_t m, int64_t n, int64_t k) {
    enum { START = (1 << CELLS_START_BITS) - 1 };
    const VEC limit = ALL((int16_t)(k << CELLS_START_BITS | START));
    VEC first = ALL(START);
    STORE(c->row[0], first);
    for (int64_t i = 1; i <= m; i++) first = ADD(first, LOAD(c->fewer[i])), STORE(c->row[i], first);
    for (int64_t j = 0; j < n; j++) {
        const VEC text = LOAD(c->text[j]);
        VEC diagonal = LOAD(c->row[0]), above = ALL((int16_t)(START - 1 - j));
        STORE(c->row[0], above);
        for (int64_t i = 1; i <= m; i++) {
            VEC before = LOAD(c->row[i]), best = MIN(CHANGED(diagonal, text, LOAD(c->letter[i]), LOAD(c->other[i])), ADD(before, LOAD(c->more[i])));
            above = MIN(best, ADD(above, LOAD(c->fewer[i])));
            STORE(c->row[i], above);
            diagonal = before;
        }
        STORE(c->last[j], above);
        for (uint32_t hits = UP_TO(above, limit); hits; hits &= hits - 1) c->hits[__builtin_ctz(hits)][j / 64] |= 1ull << j % 64;
    }
}
