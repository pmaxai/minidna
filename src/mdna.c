/* The packed file. All numbers are little-endian.
 *
 *   0       FileHeader, with a checksum of itself and of the list below
 *   HEAD    the letters, 2 bits each (genome.h), then PACKED_PAD zero bytes
 *   list    per record: length, name length, name; then per run of letters
 *           other than ACGT: gap since the last run, length * 2 + (not N), and
 *           the letter if it is not N. Numbers have 7 bits per byte.
 *
 *   index   if there is one, at a multiple of 64: the arrays `first` and `pos`
 *           of index.h, 4 bytes per number. Older files have index_more = 0,
 *           so no letters behind the words; older programs notice that they
 *           don't understand the numbers of newer ones, and scan
 *
 * Opening checks the header and the list but does not read the letters or the
 * index, which would take long. Any bytes are valid letters; the index is
 * checked where it is used. */
#include "genome.h"
#include "util.h"
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

_Static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "the packed file is mapped as it is");

static const char magic[8] = "MINIDNA\1";
enum { HEAD = 192 };

typedef struct {
    char magic[8];
    uint64_t file_size, letters, records, runs;
    uint64_t list_at, list_size, list_sum;
    uint64_t index_at, index_letters, index_step, index_count, index_more; /* 0 without an index */
    uint64_t reserved[3];
    uint64_t head_sum; /* of everything before it */
} FileHeader;
_Static_assert(sizeof(FileHeader) <= HEAD, "header too large");

static uint64_t checksum(const void *data, size_t n) {
    const uint8_t *p = data;
    uint64_t h = 0x9e3779b97f4a7c15u ^ n;
    for (; n >= 8; p += 8, n -= 8) {
        uint64_t w;
        memcpy(&w, p, 8);
        h = (h ^ w) * 0xbf58476d1ce4e5b9u;
        h ^= h >> 29;
    }
    for (; n; p++, n--) h = (h ^ *p) * 0x94d049bb133111ebu;
    return h ^ h >> 32;
}

static uint64_t head_sum(const FileHeader *h) { return checksum(h, offsetof(FileHeader, head_sum)); }

static uint64_t round64(uint64_t n) { return (n + 63) / 64 * 64; }
static uint64_t index_words(uint64_t letters) { return (1ull << 2 * letters) + 1; } /* size of `first` */

static uint64_t packed_size(uint64_t letters) { return letters / 4 + (letters % 4 != 0); }

/* --- writing -------------------------------------------------------------- */
typedef struct {
    uint8_t *p;
    int64_t n, cap;
} Bytes;

static void put(Bytes *b, const void *p, int64_t n) {
    b->p = grow(b->p, &b->cap, b->n + n, 1);
    memcpy(b->p + b->n, p, (size_t)n);
    b->n += n;
}

static void put_number(Bytes *b, uint64_t v) {
    uint8_t t[10];
    int n = 0;
    for (; v > 127; v >>= 7) t[n++] = (uint8_t)(v | 128);
    t[n++] = (uint8_t)v;
    put(b, t, n);
}

static Bytes make_list(const Genome *g) {
    Bytes b = {xmalloc(16), 0, 16}; /* never NULL, even for an empty genome */
    for (int64_t i = 0; i < g->records; i++) {
        int64_t n = (int64_t)strlen(g->rec[i].name);
        put_number(&b, (uint64_t)g->rec[i].len);
        put_number(&b, (uint64_t)n);
        put(&b, g->rec[i].name, n);
    }
    int64_t at = 0;
    for (int64_t i = 0; i < g->runs; i++) {
        const Run *r = &g->run[i];
        put_number(&b, (uint64_t)(r->start - at));
        put_number(&b, (uint64_t)r->len * 2 + (r->letter != 'N'));
        if (r->letter != 'N') put(&b, &r->letter, 1);
        at = r->start + r->len;
    }
    return b;
}

static bool write_parts(const Genome *g, FILE *f) {
    static const uint8_t zero[HEAD + PACKED_PAD];
    Bytes list = make_list(g);
    size_t packed = packed_size((uint64_t)g->letters);
    FileHeader h = {.letters = (uint64_t)g->letters, .records = (uint64_t)g->records, .runs = (uint64_t)g->runs};
    memcpy(h.magic, magic, sizeof magic);
    h.list_at = HEAD + packed + PACKED_PAD;
    h.list_size = (uint64_t)list.n;
    h.list_sum = checksum(list.p, (size_t)list.n);
    h.file_size = h.list_at + h.list_size;
    const Index *x = &g->index;
    uint64_t gap = round64(h.file_size) - h.file_size, words = 0;
    if (x->step) {
        words = index_words((uint64_t)x->letters);
        h.index_at = h.file_size + gap;
        h.index_letters = (uint64_t)x->letters, h.index_step = (uint64_t)x->step, h.index_count = (uint64_t)x->count, h.index_more = (uint64_t)x->more;
        h.file_size = h.index_at + (words + h.index_count) * 4;
    }
    h.head_sum = head_sum(&h);
    bool ok = fwrite(&h, sizeof h, 1, f) == 1 && fwrite(zero, HEAD - sizeof h, 1, f) == 1 &&
              fwrite(g->packed, 1, packed, f) == packed && fwrite(zero, PACKED_PAD, 1, f) == 1 &&
              fwrite(list.p, 1, (size_t)list.n, f) == (size_t)list.n;
    if (x->step)
        ok = ok && fwrite(zero, 1, gap, f) == gap && fwrite(x->first, 4, words, f) == words &&
             fwrite(x->pos, 4, h.index_count, f) == h.index_count;
    xfree(list.p);
    return ok;
}

bool mdna_write(const Genome *g, const char *path) {
    /* under another name first, so a failure never leaves half a file */
    size_t n = strlen(path) + 32;
    char *part = xmalloc(n);
    snprintf(part, n, "%s.part-%ld", path, (long)getpid());
    FILE *f = fopen(part, "wb");
    bool ok = f && write_parts(g, f);
    int why = errno;
    if (f && fclose(f) && ok) ok = false, why = errno;
    if (ok && rename(part, path)) ok = false, why = errno;
    if (!ok) {
        fail("cannot write %s: %s", path, strerror(why));
        if (f) unlink(part);
    }
    xfree(part);
    return ok;
}

/* --- reading -------------------------------------------------------------- */
typedef struct {
    const uint8_t *p, *end;
    bool bad;
} Reader;

static uint64_t get_number(Reader *r) {
    uint64_t v = 0;
    for (int shift = 0; shift < 63 && r->p < r->end; shift += 7) {
        uint8_t b = *r->p++;
        v |= (uint64_t)(b & 127) << shift;
        if (b < 128) return v;
    }
    r->bad = true;
    return 0;
}

static bool read_list(Genome *g, const FileHeader *h, Reader r) {
    uint64_t at = 0;
    g->rec = xcalloc((size_t)h->records, sizeof *g->rec);
    for (uint64_t i = 0; i < h->records; i++) {
        uint64_t len = get_number(&r), n = get_number(&r);
        if (r.bad || len > h->letters - at || n > (uint64_t)(r.end - r.p)) return false;
        Record *rec = &g->rec[g->records++];
        *rec = (Record){xmalloc(n + 1), (int64_t)at, (int64_t)len};
        memcpy(rec->name, r.p, n);
        rec->name[n] = 0;
        r.p += n;
        at += len;
    }
    if (at != h->letters) return false;
    at = 0;
    g->run = xcalloc((size_t)h->runs, sizeof *g->run);
    for (uint64_t i = 0; i < h->runs; i++) {
        uint64_t gap = get_number(&r), v = get_number(&r), len = v / 2;
        if (r.bad || !len || gap > h->letters - at || len > h->letters - at - gap) return false;
        if (v % 2 && r.p == r.end) return false;
        g->run[g->runs++] = (Run){(int64_t)(at + gap), (int64_t)len, v % 2 ? *r.p++ : 'N'};
        at += gap + len;
    }
    return r.p == r.end;
}

bool mdna_is(const void *data, int64_t size) {
    return size >= (int64_t)sizeof magic && !memcmp(data, magic, sizeof magic - 1);
}

bool mdna_open(Genome *g, const void *data_start, int64_t size, const char *path) {
    FileHeader h;
    const uint8_t *data = data_start;
    if (size < HEAD) return fail("%s is damaged (too short); pack the genome again", path);
    memcpy(&h, data, sizeof h);
    if (h.magic[7] != magic[7]) return fail("%s was written by another version of minidna; pack the genome again", path);
    if (h.head_sum != head_sum(&h) || h.file_size != (uint64_t)size)
        return fail("%s is damaged (header or size); pack the genome again", path);
    /* every record and run takes at least 2 bytes in the list */
    if (h.letters > (uint64_t)size * 4 || h.list_at != HEAD + packed_size(h.letters) + PACKED_PAD ||
        h.list_at > (uint64_t)size || h.list_size > (uint64_t)size - h.list_at || h.records > h.list_size ||
        h.runs > h.list_size || h.list_sum != checksum(data + h.list_at, h.list_size) ||
        !read_list(g, &h, (Reader){data + h.list_at, data + h.list_at + h.list_size, false}))
        return fail("%s is damaged (list of records); pack the genome again", path);
    if (h.index_step) {
        uint64_t at = round64(h.list_at + h.list_size);
        if (h.index_step != INDEX_STEP || h.index_letters < INDEX_MIN_LETTERS || h.index_letters > INDEX_MAX_LETTERS ||
            h.index_more > (uint64_t)index_room((int64_t)h.letters, (int)h.index_letters) || h.index_at != at || h.index_count > (uint64_t)size / 4 ||
            at + (index_words(h.index_letters) + h.index_count) * 4 != (uint64_t)size)
            return fail("%s is damaged (index); pack the genome again", path);
        const uint32_t *first = (const uint32_t *)(const void *)(data + at);
        g->index = (Index){(int)h.index_letters, (int)h.index_step, (int)h.index_more, (int64_t)h.index_count, first,
                           first + index_words(h.index_letters), true};
    }
    g->packed = data + HEAD;
    g->letters = (int64_t)h.letters;
    return true;
}
