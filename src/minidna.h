/* libminidna: finds a short piece of DNA in a genome, also with changed,
 * missing or extra letters. It always finds every match.
 *
 *     char error[256];
 *     minidna *g = minidna_open("genome.mdna", error, sizeof error);
 *     minidna_options o = {.errors = 3};
 *     minidna_search(g, "ACGTTGCATTGCAGGATCC", -1, &o, on_hit, NULL, error, sizeof error);
 *     minidna_close(g);
 *
 * The library never prints, never ends the program, and keeps no state outside
 * of what it returns. An open genome does not change, so any number of threads
 * may search in it at the same time. Every function that can fail writes the
 * reason into `error` (up to error_size bytes, always ended by a zero). */
#ifndef MINIDNA_H
#define MINIDNA_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct minidna minidna;

/* Opens a FASTA or packed (.mdna) file; NULL if that fails. */
minidna *minidna_open(const char *path, char *error, size_t error_size);

/* The same from memory: the content of such a file. A packed genome is used
 * where it is, so `data` must stay until minidna_close. */
minidna *minidna_open_memory(const void *data, size_t size, char *error, size_t error_size);

/* One sequence of plain letters, which are copied; it becomes the only record
 * and has an empty name. Any letter but A, C, G, T and U matches nothing;
 * spaces and line ends are left out. */
minidna *minidna_open_letters(const char *letters, size_t size, char *error, size_t error_size);

/* The same for many sequences: text number i becomes record number i. Searching
 * all of them at once is many times faster than one after the other. `sizes`
 * may be NULL if every text ends with a zero. */
minidna *minidna_open_texts(const char *const *texts, const size_t *sizes, int64_t count, char *error, size_t error_size);

void minidna_close(minidna *g); /* NULL is fine */

/* Records are the sequences of the genome, numbered from 0. */
int64_t minidna_records(const minidna *g);
const char *minidna_record_name(const minidna *g, int64_t record);
int64_t minidna_record_length(const minidna *g, int64_t record);
/* Writes the letters [start, end) of a record into `letters`, without a zero
 * at the end; false if there is no such piece. */
bool minidna_letters(const minidna *g, int64_t record, int64_t start, int64_t end, char *letters);

/* All zero is a good start: no errors allowed, both strands, best hits, one thread. */
typedef struct {
    int64_t errors;    /* how many a match may have, less than the pattern has letters (without exact ones) */
    bool all;          /* every end of a match; else the best of each run of neighbouring ends */
    bool forward_only; /* not the minus strand */
    bool iupac;        /* the pattern may hold R Y S W K M B D H V N */
    int threads;       /* 0 means 1 */
    /* So many first and last letters of the pattern allow no error: each has to match its own letter, one beside
     * the other. Errors are only allowed between them, and there must be fewer than letters there. For a CRISPR
     * guide with its NGG: iupac = true, exact_end = 3. */
    int64_t exact_start, exact_end;
} minidna_options;

typedef struct {
    int64_t record, start, end; /* positions in the record, from 0; end is not included */
    int64_t errors;
    char strand; /* '+' or '-' */
} minidna_hit;

/* Called for each hit, by record, end and strand, in the thread that called
 * minidna_search. Return true to go on, false to stop. It may search again. */
typedef bool (*minidna_hit_fn)(void *ctx, const minidna_hit *hit);

typedef enum { MINIDNA_OK, MINIDNA_STOPPED, MINIDNA_ERROR } minidna_result;

/* Finds one pattern; `size` is its number of letters, or -1 if it ends with a
 * zero. `options` may be NULL. */
minidna_result minidna_search(const minidna *g, const char *pattern, int64_t size, const minidna_options *options,
                              minidna_hit_fn fn, void *ctx, char *error, size_t error_size);

/* Finds many patterns at once, which is much faster than one after the other.
 * `pattern` is the number of the pattern; the hits come in that order. */
typedef bool (*minidna_hits_fn)(void *ctx, int64_t pattern, const minidna_hit *hit);
minidna_result minidna_search_many(const minidna *g, const char *const *patterns, int64_t count, const minidna_options *options,
                                   minidna_hits_fn fn, void *ctx, char *error, size_t error_size);

/* A pattern prepared once, for texts that come one at a time, as in a condition
 * on a column of a database. It does not change, so any number of threads may
 * use it at the same time. NULL if the pattern or the options are wrong. */
typedef struct minidna_pattern minidna_pattern;
minidna_pattern *minidna_prepare(const char *pattern, int64_t size, const minidna_options *options, char *error, size_t error_size);
void minidna_pattern_free(minidna_pattern *p); /* NULL is fine */

/* The same as minidna_open_letters, minidna_search and minidna_close, but about
 * 5 to 10 times faster for texts of up to 2048 letters and patterns of up to 1024
 * if they have no hit, and 2 to 3 times if they have one. Where
 * many texts are at hand at once, minidna_open_texts is faster still. */
minidna_result minidna_search_letters(const minidna_pattern *p, const char *letters, size_t size, minidna_hit_fn fn, void *ctx,
                                      char *error, size_t error_size);

#ifdef __cplusplus
}
#endif
#endif
