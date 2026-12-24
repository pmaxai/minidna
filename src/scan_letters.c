/* The two scan methods that look at every letter, "lanes" and "planes", together: each query gets the faster one. This
 * is for queries that seeds don't help with. */
#include "scan.h"
#include "util.h"
#include <math.h>
#include <string.h>

static bool planes_faster(const Genome *g, const Query *q, int64_t k, double *time) {
    const double lanes = scan_lanes_time(g, q, k), planes = lanes > scan_planes_least() && scan_planes_can(q) ? scan_planes_time(g, q, k) : INFINITY;
    *time = fmin(lanes, planes);
    return planes < lanes;
}

double scan_letters_time(const Genome *g, const Query *q, int64_t k) {
    double time;
    planes_faster(g, q, k, &time);
    return time;
}

double scan_letters_times(const Genome *g, const Query *q, int64_t n, int64_t k) {
    double all = 0, time = 0, shared = 0;
    int64_t planes = 0;
    for (int64_t i = 0; i < n; i++) {
        if (!i || q[i].m != q[i - 1].m) shared = planes_faster(g, &q[i], k, &time) ? scan_planes_turn_time(g, &q[i], k) : 0;
        /* the text is turned around once for a group */
        all += time - (shared > 0 && planes++ % PLANES_TOGETHER ? shared : 0);
    }
    return all;
}

void scan_letters(const Genome *g, const Query *q, int64_t n, const bool *leave_out, const SearchOptions *o, Windows *windows) {
    double time;
    if (n == 1 && !leave_out) {
        (planes_faster(g, q, o->k, &time) ? scan_planes : scan_lanes)(g, q, n, o, windows);
        return;
    }
    typedef struct {
        Query *q;
        Windows *windows;
        int64_t count;
    } Some;
    Some some[2] = {{0}};
    bool *planes = xcalloc((size_t)n, 1);
    for (int i = 0; i < 2; i++) some[i].q = xmalloc((size_t)n * sizeof *q), some[i].windows = xcalloc((size_t)n, sizeof *windows);
    for (int64_t i = 0; i < n; i++) {
        if (leave_out && leave_out[i]) continue;
        planes[i] = planes_faster(g, &q[i], o->k, &time);
        Some *s = &some[planes[i]];
        s->q[s->count++] = q[i];
    }
    if (some[0].count) scan_lanes(g, some[0].q, some[0].count, o, some[0].windows);
    if (some[1].count) scan_planes(g, some[1].q, some[1].count, o, some[1].windows);
    some[0].count = some[1].count = 0;
    for (int64_t i = 0; i < n; i++) {
        Some *s = &some[planes[i]];
        if (!leave_out || !leave_out[i]) windows[i] = s->windows[s->count++];
    }
    for (int i = 0; i < 2; i++) xfree(some[i].q), xfree(some[i].windows);
    xfree(planes);
}
