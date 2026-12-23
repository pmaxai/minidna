/* The library's public functions, see minidna.h. Everything runs inside
 * run_guarded (util.h), so that running out of memory is an error like others. */
#include "minidna.h"
#include "genome.h"
#include "search.h"
#include "util.h"
#include <stdio.h>
#include <string.h>

#define PUBLIC __attribute__((visibility("default")))

struct minidna {
    Genome g;
};

enum { MOST_THREADS = 256 };

/* --- opening -------------------------------------------------------------- */
typedef struct {
    const char *path;
    const void *data; /* if there is no path */
    int64_t size;
    const char *const *texts; /* or these */
    const size_t *sizes;
    int64_t count;
    minidna *result;
} Opening;

static bool open_data(Genome *g, const Opening *o) {
    if (o->texts) return texts_parse(g, o->texts, o->sizes, o->count);
    if (!mdna_is(o->data, o->size)) return fasta_parse(g, o->data, o->size, "the memory");
    const void *data = o->data;
    if ((uintptr_t)data % 8) {
        data = g->owner = xmalloc((size_t)o->size);
        memcpy(g->owner, o->data, (size_t)o->size);
    }
    return mdna_open(g, data, o->size, "the memory");
}

static void do_open(void *ctx) {
    Opening *o = ctx;
    minidna *m = xcalloc(1, sizeof *m);
    if (o->path ? genome_open(&m->g, o->path) : open_data(&m->g, o)) {
        o->result = m;
        return;
    }
    genome_close(&m->g);
    xfree(m);
}

/* Without a buffer from the caller errors go into a small one. */
static int guarded(void (*fn)(void *), void *ctx, char *error, size_t error_size) {
    char unused[8];
    if (!error || !error_size) error = unused, error_size = sizeof unused;
    *error = 0;
    return run_guarded(fn, ctx, error, error_size);
}

static minidna *open_any(Opening o, char *error, size_t error_size) {
    return guarded(do_open, &o, error, error_size) == RUN_DONE ? o.result : NULL;
}

PUBLIC minidna *minidna_open(const char *path, char *error, size_t error_size) {
    return open_any((Opening){.path = path}, error, error_size);
}

PUBLIC minidna *minidna_open_memory(const void *data, size_t size, char *error, size_t error_size) {
    return open_any((Opening){.data = data, .size = (int64_t)size}, error, error_size);
}

PUBLIC minidna *minidna_open_letters(const char *letters, size_t size, char *error, size_t error_size) {
    return open_any((Opening){.texts = &letters, .sizes = &size, .count = 1}, error, error_size);
}

PUBLIC minidna *minidna_open_texts(const char *const *texts, const size_t *sizes, int64_t count, char *error, size_t error_size) {
    static const char *const none = "";
    return open_any((Opening){.texts = texts ? texts : &none, .sizes = sizes, .count = texts ? max64(count, 0) : 0}, error, error_size);
}

PUBLIC void minidna_close(minidna *m) {
    if (!m) return;
    genome_close(&m->g);
    xfree(m);
}

/* --- records -------------------------------------------------------------- */
static bool has(const minidna *m, int64_t record) { return record >= 0 && record < m->g.records; }

PUBLIC int64_t minidna_records(const minidna *m) { return m->g.records; }
PUBLIC const char *minidna_record_name(const minidna *m, int64_t record) {
    if (!has(m, record)) return NULL;
    return m->g.rec[record].name ? m->g.rec[record].name : "";
}
PUBLIC int64_t minidna_record_length(const minidna *m, int64_t record) { return has(m, record) ? m->g.rec[record].len : -1; }

PUBLIC bool minidna_letters(const minidna *m, int64_t record, int64_t start, int64_t end, char *letters) {
    if (!has(m, record) || start < 0 || end < start || end > m->g.rec[record].len) return false;
    genome_text(&m->g, m->g.rec[record].start + start, end - start, letters);
    return true;
}

/* --- searching ------------------------------------------------------------ */
typedef struct {
    const minidna *m;
    const char *const *patterns;
    int64_t count;
    int64_t size; /* of a single pattern, or -1 */
    minidna_options o;
    minidna_hits_fn many;
    minidna_hit_fn one;
    void *ctx;
    bool ok;
} Search;

static void hand_on(void *ctx, int64_t pattern, const Hit *h, int64_t n) {
    const Search *s = ctx;
    for (int64_t i = 0; i < n; i++) {
        minidna_hit hit = {h[i].record, h[i].start, h[i].end, h[i].cost, h[i].strand ? '-' : '+'};
        if (!(s->one ? s->one(s->ctx, &hit) : s->many(s->ctx, pattern, &hit))) stop_guarded();
    }
}

static void do_search(void *ctx) {
    Search *s = ctx;
    Patterns ps = {0};
    SearchOptions o = {.k = s->o.errors, .all = s->o.all, .forward_only = s->o.forward_only};
    o.threads = (int)min64(max64(s->o.threads, 1), MOST_THREADS);
    s->ok = o.k >= 0 || fail("the number of errors must be 0 or more");
    for (int64_t i = 0; s->ok && i < s->count; i++) {
        char name[32];
        snprintf(name, sizeof name, "%lld", (long long)i);
        int64_t size = s->size >= 0 ? s->size : (int64_t)strlen(s->patterns[i]);
        s->ok = patterns_add(&ps, name, s->patterns[i], size, s->o.iupac);
        if (s->ok && o.k >= ps.p[i].len) s->ok = fail("pattern %s must have more letters than the errors allowed", name);
    }
    s->ok = s->ok && search(&s->m->g, &ps, &o, hand_on, s);
    patterns_free(&ps);
}

static minidna_result run_search(Search s, const minidna_options *options, char *error, size_t error_size) {
    if (options) s.o = *options;
    int how = guarded(do_search, &s, error, error_size);
    return how == RUN_STOPPED ? MINIDNA_STOPPED : how == RUN_DONE && s.ok ? MINIDNA_OK : MINIDNA_ERROR;
}

PUBLIC minidna_result minidna_search(const minidna *m, const char *pattern, int64_t size, const minidna_options *options,
                                     minidna_hit_fn fn, void *ctx, char *error, size_t error_size) {
    return run_search((Search){.m = m, .patterns = &pattern, .count = 1, .size = size, .one = fn, .ctx = ctx}, options, error,
                      error_size);
}

PUBLIC minidna_result minidna_search_many(const minidna *m, const char *const *patterns, int64_t count,
                                          const minidna_options *options, minidna_hits_fn fn, void *ctx, char *error,
                                          size_t error_size) {
    return run_search((Search){.m = m, .patterns = patterns, .count = count, .size = -1, .many = fn, .ctx = ctx}, options, error,
                      error_size);
}
