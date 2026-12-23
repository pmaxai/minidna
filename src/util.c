/* See util.h. Global state: the output buffer and the clock of trace(). */
#include "util.h"
#include <errno.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

bool fail(const char *format, ...) {
    char line[1024];
    va_list args;
    va_start(args, format);
    vsnprintf(line, sizeof line, format, args);
    va_end(args);
    for (char *c = line; *c; c++)
        if ((unsigned char)*c < ' ') *c = '?'; /* stays one line, whatever a file name holds */
    fprintf(stderr, "error: %s\n", line);
    return false;
}

static void *checked(void *p) {
    if (!p) {
        fail("out of memory");
        _exit(2);
    }
    return p;
}

void *xmalloc(size_t n) { return checked(malloc(n ? n : 1)); }
void *xcalloc(size_t count, size_t size) { return checked(calloc(count ? count : 1, size ? size : 1)); }
void *xrealloc(void *p, size_t n) { return checked(realloc(p, n ? n : 1)); }

void *grow(void *p, int64_t *cap, int64_t need, size_t item) {
    if (need <= *cap) return p;
    *cap = max64(need, *cap * 2 + 16);
    return xrealloc(p, (size_t)*cap * item);
}

/* --- output --------------------------------------------------------------- */
static char out_buf[1 << 16];
static size_t out_used;
static bool out_failed;

static void out_write(const char *s, size_t n) {
    while (n && !out_failed) {
        ssize_t w = write(STDOUT_FILENO, s, n);
        if (w < 0 && errno == EINTR) continue;
        if (w <= 0) {
            out_failed = true;
            fail("cannot write the output: %s", strerror(errno));
            return;
        }
        s += w;
        n -= (size_t)w;
    }
}

bool out_flush(void) {
    out_write(out_buf, out_used);
    out_used = 0;
    return !out_failed;
}

void out_bytes(const char *s, size_t n) {
    if (n > sizeof out_buf - out_used) {
        out_flush();
        if (n > sizeof out_buf) {
            out_write(s, n);
            return;
        }
    }
    memcpy(out_buf + out_used, s, n);
    out_used += n;
}

void out_str(const char *s) { out_bytes(s, strlen(s)); }
void out_char(char c) { out_bytes(&c, 1); }

void out_int(int64_t v) {
    char b[24], *e = b + sizeof b, *p = e;
    uint64_t u = v < 0 ? 0 - (uint64_t)v : (uint64_t)v;
    do *--p = (char)('0' + u % 10);
    while (u /= 10);
    if (v < 0) *--p = '-';
    out_bytes(p, (size_t)(e - p));
}

/* --- threads -------------------------------------------------------------- */
typedef struct {
    TaskFn fn;
    void *ctx;
    int64_t tasks;
    atomic_llong next;
} Pool;

typedef struct {
    Pool *pool;
    int worker;
} Worker;

static void *work(void *arg) {
    Worker *w = arg;
    Pool *p = w->pool;
    for (int64_t t; (t = atomic_fetch_add(&p->next, 1)) < p->tasks;) p->fn(p->ctx, t, w->worker);
    return NULL;
}

void run_tasks(int threads, int64_t tasks, TaskFn fn, void *ctx) {
    if (threads > tasks) threads = (int)max64(tasks, 1);
    Pool pool = {.fn = fn, .ctx = ctx, .tasks = tasks};
    atomic_init(&pool.next, 0);
    pthread_t *id = xmalloc((size_t)threads * sizeof *id);
    Worker *w = xmalloc((size_t)threads * sizeof *w);
    int started = 1;
    for (int i = 0; i < threads; i++) w[i] = (Worker){&pool, i};
    /* a thread that cannot start is no error: the others do its tasks */
    while (started < threads && !pthread_create(&id[started], NULL, work, &w[started])) started++;
    work(&w[0]);
    for (int i = 1; i < started; i++) pthread_join(id[i], NULL);
    free(id);
    free(w);
}

/* --- processor ------------------------------------------------------------ */
int cpu_level(void) {
    int level = 0;
#if defined(__x86_64__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("bmi2")) level = 2;
    if (level == 2 && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
        __builtin_cpu_supports("avx512dq") && __builtin_cpu_supports("avx512vl"))
        level = 3;
#endif
    const char *limit = getenv("MINIDNA_CPU");
    if (limit && !strcmp(limit, "plain")) level = 0;
    if (limit && !strcmp(limit, "avx2") && level > 2) level = 2;
    return level;
}

double now_ms(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec * 1e3 + (double)t.tv_nsec / 1e6;
}

void trace(const char *format, ...) {
    static double last;
    static int on = -1;
    if (on < 0) {
        on = getenv("MINIDNA_TRACE") != NULL;
        last = now_ms();
    }
    if (!on) return;
    va_list args;
    va_start(args, format);
    fprintf(stderr, "%9.3f ms  ", now_ms() - last);
    vfprintf(stderr, format, args);
    fputc('\n', stderr);
    va_end(args);
    last = now_ms();
}
