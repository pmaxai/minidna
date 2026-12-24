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

/* For many short pieces: a place with room for n bytes (NULL if n is too large for the buffer), and where what was written there ends. */
char *out_room(size_t n);
void out_until(const char *end);
/* Writes a number that is not negative, up to 20 bytes, and returns the end. */
char *out_digits(char *at, uint64_t v);
#endif
