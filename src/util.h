/* Small helpers: errors, allocation that never returns NULL, running tasks on several threads, and what the processor can do. */
#ifndef UTIL_H
#define UTIL_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define PRINTF_LIKE(a, b) __attribute__((format(printf, a, b)))

/* Prints "error: ..." as one line to stderr, or inside run_guarded keeps the
 * text for its caller. Returns false. */
bool fail(const char *format, ...) PRINTF_LIKE(1, 2);

/* A whole number from 0 up, and nothing else. */
bool parse_number(const char *s, int64_t *out);

/* Memory. When it runs out, the program ends with an error, or run_guarded returns. */
void *xmalloc(size_t n);
void *xmalloc_large(size_t n); /* in pages of 2 MB where possible: faster when used all over */
void *xcalloc(size_t count, size_t size);
void *xcalloc_large(size_t n); /* zeros, in large pages */
void *xrealloc(void *p, size_t n);
void xfree(void *p); /* for all of them, and for a Mapping */

#ifdef MINIDNA_CHECK
/* For tests: that many blocks can still be had, then memory has run out; negative: no limit. */
void limit_memory(long blocks);
#endif

/* A file mapped for reading; xfree unmaps it. NULL if it can't be mapped. */
typedef struct {
    void *data;
    int64_t size;
} Mapping;
Mapping *map_file(int fd, int64_t size);

/* Runs fn(ctx) so that neither running out of memory nor stop_guarded ends the
 * program: then everything fn has allocated and not yet freed is freed.
 * Errors go into `error`. After RUN_DONE the memory stays, and fn itself says
 * through ctx whether it worked. Works across run_tasks; can be nested. */
typedef struct Guard Guard;
enum { RUN_DONE, RUN_FAILED, RUN_STOPPED };
int run_guarded(void (*fn)(void *ctx), void *ctx, char *error, size_t error_size);
_Noreturn void stop_guarded(void);

/* Makes room for `need` items in an array that has `*cap`; at least doubles. */
void *grow(void *p, int64_t *cap, int64_t need, size_t item);

/* Fetches what a scan needs soon: the processor does that on its own, but
 * only up to the end of a page of 4 KB, which halves the speed. */
static inline void fetch_ahead(const void *p, int64_t bytes) {
    enum { AHEAD = 2048, LINE = 64 };
    for (int64_t i = 0; i < bytes; i += LINE) __builtin_prefetch((const char *)p + AHEAD + i);
}

static inline int64_t min64(int64_t a, int64_t b) { return a < b ? a : b; }
static inline int64_t max64(int64_t a, int64_t b) { return a > b ? a : b; }

/* Calls fn(ctx, task, worker) for every task 0..tasks-1 on up to `threads`
 * threads and waits; worker is 0..threads-1. Tasks start in order. */
typedef void (*TaskFn)(void *ctx, int64_t task, int worker);
void run_tasks(int threads, int64_t tasks, TaskFn fn, void *ctx);
/* The same, but the calling thread, which is worker 0, first does beside(ctx), while the others begin with the tasks. */
void run_tasks_beside(int threads, int64_t tasks, TaskFn fn, void (*beside)(void *ctx), void *ctx);

/* 0: plain C, 1: SSSE3, 2: AVX2, 3: AVX-512 (F, BW, DQ, VL), 4: also VBMI,
 * VBMI2 (shuffles of single bytes across 64) and VPOPCNTDQ. MINIDNA_CPU=plain|sse|avx2|avx512
 * lowers it, for tests and comparisons. */
enum { CPU_LEVELS = 5 };
int cpu_level(void);

/* The value of one of the MINIDNA_... variables, NULL if it is not set. The
 * library does not look at the environment: that takes longer than a search in
 * a short text, and is none of its business. */
const char *setting(const char *name);

double now_ms(void);
/* With MINIDNA_TRACE=1: a line on stderr with the time since the last one. */
void trace(const char *format, ...) PRINTF_LIKE(1, 2);
#endif
