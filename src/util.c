/* See util.h. There is no global state but the clock of trace(), which the
 * library leaves out. */
#include "util.h"
#include <errno.h>
#include <pthread.h>
#include <sched.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <time.h>
#include <unistd.h>

/* --- memory and errors ---------------------------------------------------- */
/* Every block of memory begins with a Head. Blocks made inside run_guarded are
 * in the list of their Guard, so that they can all be freed when it is left early. */
typedef struct Head {
    struct Head *before, *after;
    Guard *guard; /* NULL: not in a list */
    size_t is_map; /* the block is a Mapping, which has to be unmapped */
} Head;
_Static_assert(sizeof(Head) % 16 == 0, "blocks stay aligned like those of malloc");

struct Guard {
    pthread_mutex_t lock; /* for the list and the error */
    Head list;            /* a ring; this one is no block */
    char *error;
    size_t error_size;
    atomic_int how; /* RUN_FAILED or RUN_STOPPED once it is being left early */
};

/* Where to go when this thread has to give up. */
typedef struct {
    Guard *guard;
    jmp_buf leave;
} Frame;

static _Thread_local Frame *frame;

bool fail(const char *format, ...) {
    char line[1024];
    va_list args;
    va_start(args, format);
    vsnprintf(line, sizeof line, format, args);
    va_end(args);
    for (char *c = line; *c; c++)
        if ((unsigned char)*c < ' ') *c = '?'; /* stays one line, whatever a file name holds */
    if (!frame) {
        fprintf(stderr, "error: %s\n", line);
        return false;
    }
    pthread_mutex_lock(&frame->guard->lock);
    snprintf(frame->guard->error, frame->guard->error_size, "%s", line);
    pthread_mutex_unlock(&frame->guard->lock);
    return false;
}

static _Noreturn void leave(int how) {
    if (!frame) _exit(2);
    atomic_store(&frame->guard->how, how);
    longjmp(frame->leave, 1);
}

_Noreturn void stop_guarded(void) { leave(RUN_STOPPED); }

static _Noreturn void no_memory(void) {
    fail("out of memory");
    leave(RUN_FAILED);
}

static void enlist(Head *h) {
    Guard *g = h->guard = frame ? frame->guard : NULL;
    if (!g) return;
    pthread_mutex_lock(&g->lock);
    h->before = &g->list;
    h->after = g->list.after;
    h->after->before = h;
    g->list.after = h;
    pthread_mutex_unlock(&g->lock);
}

static void delist(Head *h) {
    Guard *g = h->guard;
    if (!g) return;
    pthread_mutex_lock(&g->lock);
    h->before->after = h->after;
    h->after->before = h->before;
    pthread_mutex_unlock(&g->lock);
}

static void *start_block(Head *h) {
    if (!h) no_memory();
    h->is_map = 0;
    enlist(h);
    return h + 1;
}

#ifdef MINIDNA_CHECK
static atomic_long blocks_left = -1;
void limit_memory(long blocks) { atomic_store(&blocks_left, blocks); }
#endif

static size_t with_head(size_t n) {
#ifdef MINIDNA_CHECK
    long left = atomic_load(&blocks_left);
    if (left == 0) no_memory();
    if (left > 0) atomic_store(&blocks_left, left - 1);
#endif
    if (n > PTRDIFF_MAX - sizeof(Head)) no_memory();
    return n + sizeof(Head);
}

void *xmalloc(size_t n) { return start_block(malloc(with_head(n))); }

void *xcalloc(size_t count, size_t size) {
    if (size && count > PTRDIFF_MAX / size) no_memory();
    return start_block(calloc(1, with_head(count * size)));
}

void *xrealloc(void *p, size_t n) {
    if (!p) return xmalloc(n);
    Head *h = (Head *)p - 1;
    n = with_head(n);
    delist(h);
    Head *bigger = realloc(h, n);
    enlist(bigger ? bigger : h); /* the old block is still there after a failure */
    if (!bigger) no_memory();
    return bigger + 1;
}

/* Asks for large pages for a new block. */
static void *with_large_pages(void *p, size_t n) {
#ifdef MADV_HUGEPAGE
    const uintptr_t page = (uintptr_t)1 << 21, from = ((uintptr_t)p + page - 1) / page * page, to = ((uintptr_t)p + n) / page * page;
    if (to > from) madvise((void *)from, to - from, MADV_HUGEPAGE);
#else
    (void)n;
#endif
    return p;
}

void *xmalloc_large(size_t n) { return with_large_pages(xmalloc(n), n); }
void *xcalloc_large(size_t n) { return with_large_pages(xcalloc(1, n), n); }

static void free_block(Head *h) {
    if (h->is_map) {
        Mapping *m = (Mapping *)(void *)(h + 1);
        munmap(m->data, (size_t)m->size);
    }
    free(h);
}

void xfree(void *p) {
    if (!p) return;
    Head *h = (Head *)p - 1;
    delist(h);
    free_block(h);
}

Mapping *map_file(int fd, int64_t size) {
    Mapping *m = xmalloc(sizeof *m);
    m->data = mmap(NULL, (size_t)size, PROT_READ, MAP_PRIVATE, fd, 0);
    m->size = size;
    if (m->data != MAP_FAILED) {
        ((Head *)(void *)m - 1)->is_map = 1;
        return m;
    }
    xfree(m);
    return NULL;
}

static void run_in_frame(Frame *f, void (*fn)(void *ctx), void *ctx) {
    Frame *outer = frame;
    frame = f;
    if (!setjmp(f->leave)) fn(ctx);
    frame = outer;
}

int run_guarded(void (*fn)(void *ctx), void *ctx, char *error, size_t error_size) {
    Guard g = {.error = error, .error_size = error_size};
    pthread_mutex_init(&g.lock, NULL);
    g.list.before = g.list.after = &g.list;
    atomic_init(&g.how, RUN_DONE);
    Frame f = {.guard = &g};
    run_in_frame(&f, fn, ctx);
    int how = atomic_load(&g.how);
    for (Head *h = g.list.after, *next; h != &g.list; h = next) {
        next = h->after;
        h->guard = NULL;
        if (how != RUN_DONE) free_block(h);
    }
    pthread_mutex_destroy(&g.lock);
    return how;
}

void *grow(void *p, int64_t *cap, int64_t need, size_t item) {
    if (need <= *cap) return p;
    *cap = max64(need, *cap * 2 + 16);
    return xrealloc(p, (size_t)*cap * item);
}

bool parse_number(const char *s, int64_t *out) {
    char *end;
    errno = 0;
    long long v = strtoll(s, &end, 10);
    if (errno || *s < '0' || *s > '9' || *end) return false;
    *out = v;
    return true;
}

/* --- threads -------------------------------------------------------------- */
/* Linux often lets a new thread begin on the processor of the one that starts it, where it has to wait for several
 * milliseconds although others are idle; a short search is over by then. So a worker begins on any other one that is
 * allowed, and from then on it may run on all of them again. */
#if defined(__linux__) && defined(__GLIBC__)
typedef struct {
    cpu_set_t all, others;
    bool known;
} Processors;

static void processors_find(Processors *p) {
    const int here = sched_getcpu();
    p->known = false;
    if (here < 0 || here >= CPU_SETSIZE || sched_getaffinity(0, sizeof p->all, &p->all)) return;
    p->others = p->all;
    CPU_CLR(here, &p->others);
    p->known = CPU_COUNT(&p->others) > 0;
}

static bool start_thread(pthread_t *id, const Processors *p, void *(*fn)(void *), void *arg) {
    pthread_attr_t attr;
    if (p->known && !pthread_attr_init(&attr)) {
        const bool started = !pthread_attr_setaffinity_np(&attr, sizeof p->others, &p->others) && !pthread_create(id, &attr, fn, arg);
        pthread_attr_destroy(&attr);
        if (started) return true;
    }
    return !pthread_create(id, NULL, fn, arg);
}

static void processors_allow(const Processors *p) {
    if (p->known) sched_setaffinity(0, sizeof p->all, &p->all);
}
#else
typedef int Processors;
static void processors_find(Processors *p) { *p = 0; }
static bool start_thread(pthread_t *id, const Processors *p, void *(*fn)(void *), void *arg) { return (void)p, !pthread_create(id, NULL, fn, arg); }
static void processors_allow(const Processors *p) { (void)p; }
#endif

typedef struct {
    TaskFn fn;
    void (*beside)(void *ctx); /* for worker 0, or NULL */
    void *ctx;
    int64_t tasks;
    Processors processors;
    atomic_llong next;
    Guard *guard; /* of the thread that called run_tasks */
} Pool;

typedef struct {
    Pool *pool;
    int worker;
} Worker;

static void work(void *arg) {
    Worker *w = arg;
    Pool *p = w->pool;
    if (p->beside && !w->worker) p->beside(p->ctx);
    for (int64_t t; (t = atomic_fetch_add(&p->next, 1)) < p->tasks;) p->fn(p->ctx, t, w->worker);
}

/* Every worker has a frame of its own, so none jumps out of another one's stack. */
static void *work_guarded(void *arg) {
    Worker *w = arg;
    if (w->worker) processors_allow(&w->pool->processors);
    if (!w->pool->guard) {
        work(w);
        return NULL;
    }
    Frame f = {.guard = w->pool->guard};
    run_in_frame(&f, work, w);
    if (atomic_load(&f.guard->how) != RUN_DONE) atomic_store(&w->pool->next, w->pool->tasks); /* the others stop, too */
    return NULL;
}

void run_tasks(int threads, int64_t tasks, TaskFn fn, void *ctx) { run_tasks_beside(threads, tasks, fn, NULL, ctx); }

void run_tasks_beside(int threads, int64_t tasks, TaskFn fn, void (*beside)(void *ctx), void *ctx) {
    if (threads > tasks + (beside != NULL)) threads = (int)max64(tasks + (beside != NULL), 1);
    if (threads == 1) { /* nothing to wait for or to stop */
        if (beside) beside(ctx);
        for (int64_t i = 0; i < tasks; i++) fn(ctx, i, 0);
        return;
    }
    Pool pool = {.fn = fn, .beside = beside, .ctx = ctx, .tasks = tasks, .guard = frame ? frame->guard : NULL};
    atomic_init(&pool.next, 0);
    pthread_t *id = xmalloc((size_t)threads * sizeof *id);
    Worker *w = xmalloc((size_t)threads * sizeof *w);
    int started = 1;
    processors_find(&pool.processors);
    for (int i = 0; i < threads; i++) w[i] = (Worker){&pool, i};
    /* a thread that cannot start is no error: the others do its tasks */
    while (started < threads && start_thread(&id[started], &pool.processors, work_guarded, &w[started])) started++;
    work_guarded(&w[0]);
    for (int i = 1; i < started; i++) pthread_join(id[i], NULL);
    if (pool.guard && atomic_load(&pool.guard->how) != RUN_DONE) leave(atomic_load(&pool.guard->how));
    xfree(id);
    xfree(w);
}

/* --- processor ------------------------------------------------------------ */
const char *setting(const char *name) {
#ifdef MINIDNA_LIBRARY
    (void)name;
    return NULL;
#else
    return getenv(name);
#endif
}

static int find_cpu_level(void) {
#if defined(__x86_64__)
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("ssse3") || !__builtin_cpu_supports("popcnt")) return 0;
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("bmi2")) return 1;
    if (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512bw") || !__builtin_cpu_supports("avx512dq") ||
        !__builtin_cpu_supports("avx512vl"))
        return 2;
    if (!__builtin_cpu_supports("avx512vbmi") || !__builtin_cpu_supports("avx512vbmi2") ||
        !__builtin_cpu_supports("avx512vpopcntdq"))
        return 3;
    return 4;
#else
    return 0;
#endif
}

int cpu_level(void) {
    int level = find_cpu_level();
    const char *limit = setting("MINIDNA_CPU");
    if (!limit) return level;
    if (!strcmp(limit, "plain")) return 0;
    if (!strcmp(limit, "sse") && level > 1) return 1;
    if (!strcmp(limit, "avx2") && level > 2) return 2;
    if (!strcmp(limit, "avx512") && level > 3) return 3;
    return level;
}

double now_ms(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec * 1e3 + (double)t.tv_nsec / 1e6;
}

void trace(const char *format, ...) {
#ifdef MINIDNA_LIBRARY
    (void)format;
#else
    static double last;
    static int on = -1;
    if (on < 0) {
        on = setting("MINIDNA_TRACE") != NULL;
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
#endif
}
