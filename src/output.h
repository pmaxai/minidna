/* Output of the command line. */
#ifndef OUTPUT_H
#define OUTPUT_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Buffered output to stdout. out_flush returns false after a write error. */
void out_bytes(const char *s, size_t n);
void out_str(const char *s);
void out_char(char c);
void out_int(int64_t v);
bool out_flush(void);
#endif
