/* See output.h. Only the command line uses this, not the library. */
#include "output.h"
#include <errno.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>

static char out_buf[1 << 16];
static size_t out_used;
static bool out_failed;

static void out_write(const char *s, size_t n) {
    while (n && !out_failed) {
        ssize_t w = write(STDOUT_FILENO, s, n);
        if (w < 0 && errno == EINTR) continue;
        if (w <= 0) {
            out_failed = true;
            fprintf(stderr, "error: cannot write the output: %s\n", strerror(errno));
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
