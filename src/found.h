/* For the filters that look at many positions at once: writes down where. */
#ifndef FOUND_H
#define FOUND_H

/* Writes the numbers of the bits set in `hit`, which may be 0. Nearly always there are few, so
 * the first ones are written without looking how many there are: guessing that
 * wrongly would cost more than all the rest. */
#define WRITE_FOUND(few, count_trailing_zeros)                                                                         \
    int found_now = _mm_popcnt_u64(hit);                                                                               \
    for (int j = 0; j < few; j++, hit &= hit - 1) out[n + j] = (uint16_t)(i + (int64_t)count_trailing_zeros(hit));     \
    if (__builtin_expect(found_now > few, 0))                                                                          \
        for (int j = few; hit; j++, hit &= hit - 1) out[n + j] = (uint16_t)(i + (int64_t)count_trailing_zeros(hit));   \
    n += found_now
#endif
