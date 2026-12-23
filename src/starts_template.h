/* The inner loop of starts.c. Included once per vector width with VEC, LANES
 * (numbers in it), CELL (their type), WIDEST (diagonals), NAME(x), TARGET and these operations defined: LOAD,
 * STORE, ALL(x) (the same number everywhere), ADD, MIN, NONE(a, b, x) (x where a and b have no
 * common bit, else 0), UP(before, v) and DOWN(v, behind) (every number one lane
 * up or down, filled from the neighbouring vector).
 *
 * Works through the band d = 0 .. width-1 of diagonals, two steps per letter.
 * A step has the cells with row + column = t, which are all even or all odd
 * diagonals and depend only on the two steps before; so no cell waits for its
 * neighbour. In the rows before the first one everything fits, so a diagonal
 * keeps what it begins with. Lane l of `half[p]` is diagonal 2l + p. */
TARGET static inline __attribute__((always_inline)) void NAME(band)(const Band *b, int vectors) {
    VEC half[2][WIDEST / 2 / LANES];
    const VEC one = ALL((CELL)b->one), limit = ALL((CELL)b->limit);
    for (int p = 0; p < 2; p++) {
        CELL from[WIDEST / 2];
        for (int l = 0; l < vectors * LANES; l++) from[l] = (CELL)(b->first_row ? b->first_row[2 * l + p] : b->width - 1 - (2 * l + p));
        for (int v = 0; v < vectors; v++) half[p][v] = LOAD(from + v * LANES);
    }
    int64_t last = 2 * b->m + b->first + b->n;
    for (int64_t t = 2; t < last; t++) {
        int p = (int)(t & 1);
        const CELL *pattern = (const CELL *)b->pattern + b->m - t / 2, *text = (const CELL *)b->text + (t + 1) / 2 - 1;
        VEC *now = half[p], *other = half[1 - p], before = limit;
        for (int v = 0; v < vectors; v++) {
            VEC same = other[v], beside;
            if (p) beside = DOWN(same, v + 1 < vectors ? other[v + 1] : limit);
            else beside = UP(before, same);
            before = same;
            VEC changed = NONE(LOAD(pattern + v * LANES), LOAD(text + v * LANES), one);
            VEC along = MIN(ADD(now[v], changed), limit);
            now[v] = MIN(along, ADD(MIN(same, beside), one));
        }
        int64_t d = t - 2 * b->m; /* the diagonal that has reached the last row */
        if (d >= b->first) STORE((CELL *)b->out + (d - b->first) * LANES, now[d / 2 / LANES]);
    }
}

TARGET static void NAME(run)(const Band *b) {
    int vectors = (int)(b->width / 2 / LANES);
    if (vectors == 1) NAME(band)(b, 1);
    else NAME(band)(b, vectors);
}
