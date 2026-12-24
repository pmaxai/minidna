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

char *out_room(size_t n) {
    if (n > sizeof out_buf) return NULL;
    if (n > sizeof out_buf - out_used) out_flush();
    return out_buf + out_used;
}

void out_until(const char *end) { out_used = (size_t)(end - out_buf); }

char *out_digits(char *at, uint64_t v) {
#define TEN(a) #a "0" #a "1" #a "2" #a "3" #a "4" #a "5" #a "6" #a "7" #a "8" #a "9"
    static const char two[] = TEN(0) TEN(1) TEN(2) TEN(3) TEN(4) TEN(5) TEN(6) TEN(7) TEN(8) TEN(9);
    int digits = 1;
    for (uint64_t limit = 10; digits < 20 && v >= limit; limit *= 10) digits++;
    char *end = at + digits, *p = end;
    for (; v >= 100; v /= 100) memcpy(p -= 2, two + v % 100 * 2, 2);
    if (v >= 10) memcpy(p - 2, two + v * 2, 2);
    else p[-1] = (char)('0' + v);
    return end;
}

void out_int(int64_t v) {
    char b[24], *p = b;
    if (v < 0) *p++ = '-';
    out_bytes(b, (size_t)(out_digits(p, v < 0 ? 0 - (uint64_t)v : (uint64_t)v) - b));
}
