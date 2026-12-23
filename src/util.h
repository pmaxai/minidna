/* Small helpers: allocation that never returns NULL, buffered output,
 * running tasks on several threads, and what the processor can do. */
#ifndef UTIL_H
#define UTIL_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define PRINTF_LIKE(a, b) __attribute__((format(printf, a, b)))

/* Prints "error: ..." as one line to stderr and returns false. */
bool fail(const char *format, ...) PRINTF_LIKE(1, 2);
/* Quietly: only keeps the text, without "error: ", for fail_text(). */
void fail_quietly(bool quiet);
const char *fail_text(void);

/* A whole number from 0 up, and nothing else. */
bool parse_number(const char *s, int64_t *out);

/* Allocation; ends the program with an error when memory runs out. */
void *xmalloc(size_t n);
void *xmalloc_large(size_t n); /* in pages of 2 MB where possible: faster when used all over */
void *xcalloc(size_t count, size_t size);
void *xrealloc(void *p, size_t n);
/* Makes room for `need` items in an array that has `*cap`; at least doubles. */
void *grow(void *p, int64_t *cap, int64_t need, size_t item);

static inline int64_t min64(int64_t a, int64_t b) { return a < b ? a : b; }
static inline int64_t max64(int64_t a, int64_t b) { return a > b ? a : b; }

/* Buffered output to stdout. out_flush returns false after a write error. */
void out_bytes(const char *s, size_t n);
void out_str(const char *s);
void out_char(char c);
void out_int(int64_t v);
bool out_flush(void);

/* Calls fn(ctx, task, worker) for every task 0..tasks-1 on up to `threads`
 * threads and waits; worker is 0..threads-1. Tasks start in order. */
typedef void (*TaskFn)(void *ctx, int64_t task, int worker);
void run_tasks(int threads, int64_t tasks, TaskFn fn, void *ctx);

/* 0: plain C, 2: AVX2, 3: AVX-512 (F, BW, DQ, VL). MINIDNA_CPU=plain|avx2
 * lowers it, for tests and comparisons. */
int cpu_level(void);

double now_ms(void);
/* With MINIDNA_TRACE=1: a line on stderr with the time since the last one. */
void trace(const char *format, ...) PRINTF_LIKE(1, 2);
#endif
