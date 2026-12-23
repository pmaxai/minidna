/* Opening, closing and reading letters of a genome. See genome.h. */
#include "genome.h"
#include "util.h"
#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

static bool read_all(FileData *f, int fd) {
    int64_t cap = 0;
    f->mapped = false;
    for (;;) {
        f->data = grow(f->data, &cap, f->size + (1 << 16), 1);
        ssize_t n = read(fd, (char *)f->data + f->size, (size_t)(cap - f->size));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return n == 0;
        f->size += n;
    }
}

bool file_load(FileData *f, const char *path) {
    *f = (FileData){0};
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    struct stat st;
    if (fd < 0 || fstat(fd, &st)) {
        fail("cannot open %s: %s", path, strerror(errno));
        if (fd >= 0) close(fd);
        return false;
    }
    bool ok = true;
    if (S_ISREG(st.st_mode) && st.st_size > 0) {
        void *map = mmap(NULL, (size_t)st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
        if (map != MAP_FAILED) *f = (FileData){map, st.st_size, true};
    }
    if (!f->mapped) ok = read_all(f, fd);
    if (!ok) {
        fail("cannot read %s: %s", path, strerror(errno));
        file_free(f);
    }
    close(fd);
    return ok;
}

void file_free(FileData *f) {
    if (f->mapped) munmap(f->data, (size_t)f->size);
    else free(f->data);
    *f = (FileData){0};
}

bool genome_open(Genome *g, const char *path) {
    *g = (Genome){0};
    FileData f;
    if (!file_load(&f, path)) return false;
    bool ok;
    if (!mdna_is(f.data, f.size)) {
        ok = fasta_parse(g, f.data, f.size, path);
        file_free(&f);
    } else if (!f.mapped) {
        ok = fail("%s is a packed genome and must be a regular file, not a pipe", path);
        file_free(&f);
    } else {
        ok = mdna_open(g, f.data, f.size, path);
        if (!ok) file_free(&f);
    }
    if (!ok) genome_close(g);
    return ok;
}

void genome_close(Genome *g) {
    for (int64_t i = 0; i < g->records; i++) free(g->rec[i].name);
    free(g->rec);
    free(g->run);
    if (!g->index.mapped) {
        free((void *)(uintptr_t)g->index.first);
        free((void *)(uintptr_t)g->index.pos);
    }
    if (g->map) munmap(g->map, (size_t)g->map_size);
    else free((void *)(uintptr_t)g->packed);
    *g = (Genome){0};
}

void genome_expect(const Genome *g, bool scattered) {
    if (g->map) madvise(g->map, (size_t)g->map_size, scattered ? MADV_RANDOM : MADV_NORMAL);
}

int64_t genome_record_at(const Genome *g, int64_t pos) {
    int64_t lo = 0, hi = g->records - 1; /* the last record that starts at or before pos */
    while (lo < hi) {
        int64_t mid = (lo + hi + 1) / 2;
        if (g->rec[mid].start <= pos) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

/* The first run that ends behind pos. */
static int64_t first_run(const Genome *g, int64_t pos) {
    int64_t lo = 0, hi = g->runs;
    while (lo < hi) {
        int64_t mid = (lo + hi) / 2;
        if (g->run[mid].start + g->run[mid].len > pos) hi = mid;
        else lo = mid + 1;
    }
    return lo;
}

/* Unpacks with four output bytes per packed byte, then puts the runs in. */
static void unpack(const Genome *g, int64_t pos, int64_t n, uint8_t *out, const uint32_t table[256], bool letters) {
    int64_t i = 0;
    for (; i < n && (pos + i) % 4; i++) out[i] = (uint8_t)(table[g->packed[(pos + i) / 4]] >> (8 * ((pos + i) % 4)));
    for (; i + 4 <= n; i += 4) memcpy(out + i, &table[g->packed[(pos + i) / 4]], 4);
    for (; i < n; i++) out[i] = (uint8_t)(table[g->packed[(pos + i) / 4]] >> (8 * ((pos + i) % 4)));
    for (int64_t r = first_run(g, pos); r < g->runs && g->run[r].start < pos + n; r++) {
        int64_t a = max64(g->run[r].start, pos), b = min64(g->run[r].start + g->run[r].len, pos + n);
        memset(out + (a - pos), letters ? g->run[r].letter : 4, (size_t)(b - a));
    }
}

static void make_table(uint32_t table[256], const uint8_t value[4]) {
    for (int b = 0; b < 256; b++) {
        table[b] = 0;
        for (int i = 0; i < 4; i++) table[b] |= (uint32_t)value[b >> (2 * i) & 3] << (8 * i);
    }
}

void genome_codes(const Genome *g, int64_t pos, int64_t n, uint8_t *code) {
#define B4(b) ((b) & 3u) | ((b) >> 2 & 3u) << 8 | ((b) >> 4 & 3u) << 16 | ((b) >> 6 & 3u) << 24
#define B16(b) B4(b), B4((b) + 1), B4((b) + 2), B4((b) + 3)
#define B64(b) B16(b), B16((b) + 4), B16((b) + 8), B16((b) + 12)
#define B256(b) B64(b), B64((b) + 16), B64((b) + 32), B64((b) + 48)
    static const uint32_t table[256] = {B256(0u), B256(64u), B256(128u), B256(192u)};
    unpack(g, pos, n, code, table, false);
}

void genome_text(const Genome *g, int64_t pos, int64_t n, char *text) {
    uint32_t table[256];
    make_table(table, (const uint8_t *)"ACGT");
    unpack(g, pos, n, (uint8_t *)text, table, true);
}
