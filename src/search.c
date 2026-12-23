/* Chooses the scan method and runs both steps for batches of patterns. */
#include "search.h"
#include "scan.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

void windows_add(Windows *ws, int64_t lo, int64_t hi) {
    if (ws->count && lo <= ws->w[ws->count - 1].hi) {
        ws->w[ws->count - 1].hi = max64(ws->w[ws->count - 1].hi, hi);
        return;
    }
    ws->w = grow(ws->w, &ws->cap, ws->count + 1, sizeof *ws->w);
    ws->w[ws->count++] = (Window){lo, hi};
}

/* Everything is a window: verify.c then does the whole work. */
static void find_all(const Genome *g, const Query *q, int64_t n, const SearchOptions *o, Windows *windows) {
    (void)q, (void)o;
    for (int64_t i = 0; i < n; i++) windows_add(&windows[i], 0, g->letters);
}

static const struct {
    const char *name;
    FindFn find;
} methods[] = {
    {"seeds", scan_seeds},
    {"myers64", find_all},
};
enum { METHODS = sizeof methods / sizeof *methods };

static FindFn choose_method(void) {
    const char *want = getenv("MINIDNA_SCAN");
    if (!want || !*want) return methods[0].find;
    char names[256] = "";
    for (int i = 0; i < METHODS; i++) {
        if (!strcmp(want, methods[i].name)) return methods[i].find;
        strcat(strcat(names, i ? ", " : ""), methods[i].name);
    }
    fail("MINIDNA_SCAN=%s is unknown; it can be: %s", want, names);
    return NULL;
}

bool search(const Genome *g, const Patterns *ps, const SearchOptions *o, HitFn fn, void *ctx) {
    enum { BATCH = 1024 };
    FindFn find = choose_method();
    if (!find) return false;
    int strands = o->forward_only ? 1 : 2;
    Query *q = xmalloc(BATCH * 2 * sizeof *q);
    Windows *windows = xmalloc(BATCH * 2 * sizeof *windows);
    for (int64_t from = 0; from < ps->count; from += BATCH) {
        int64_t n = 0;
        for (int64_t i = from; i < min64(from + BATCH, ps->count); i++)
            for (int s = 0; s < strands; s++) query_make(&q[n++], &ps->p[i], i, s);
        memset(windows, 0, (size_t)n * sizeof *windows);
        trace("%lld queries", (long long)n);
        find(g, q, n, o, windows);
        trace("windows found");
        verify(g, q, n, windows, o, fn, ctx);
        trace("windows verified");
        for (int64_t i = 0; i < n; i++) {
            query_free(&q[i]);
            free(windows[i].w);
        }
    }
    free(q);
    free(windows);
    return true;
}
