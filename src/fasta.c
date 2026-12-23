/* FASTA as it comes: any line width, CRLF, blank lines, lower case, U for T,
 * other letters (kept as runs), empty records. See genome.h. */
#include "genome.h"
#include "util.h"
#include <stdlib.h>
#include <string.h>

enum { OTHER = 4, SPACE = 5 };

typedef struct {
    Genome *g;
    uint8_t *packed;
    int64_t rec_cap, run_cap;
    int level;         /* cpu_level() */
    uint8_t code[256]; /* 0-3, OTHER or SPACE */
} Parser;

/* Letters are 1 more than their code here, so that OTHER is what is not listed. */
static const uint8_t letter_code[256] = {[' '] = SPACE + 1, ['\t'] = SPACE + 1, ['\r'] = SPACE + 1, ['\n'] = SPACE + 1, ['\v'] = SPACE + 1,
                                         ['\f'] = SPACE + 1, ['A'] = 1, ['C'] = 2, ['G'] = 3, ['T'] = 4, ['U'] = 4,
                                         ['a'] = 1, ['c'] = 2, ['g'] = 3, ['t'] = 4, ['u'] = 4};
static uint8_t code_of(uint8_t c) { return letter_code[c] ? letter_code[c] - 1 : OTHER; }

static void fill_codes(uint8_t code[256]) {
    for (int c = 0; c < 256; c++) code[c] = code_of((uint8_t)c);
}

static void add_other(Parser *p, uint8_t c) {
    Genome *g = p->g;
    if (c >= 'a' && c <= 'z') c = (uint8_t)(c - 32);
    Run *last = g->runs ? &g->run[g->runs - 1] : NULL;
    if (last && last->letter == c && last->start + last->len == g->letters) {
        last->len++;
    } else {
        g->run = grow(g->run, &p->run_cap, g->runs + 1, sizeof *g->run);
        g->run[g->runs++] = (Run){g->letters, 1, c};
    }
    g->letters++; /* the packed letter stays 0 */
}

static void add_letter(Parser *p, uint8_t c) {
    uint8_t code = p->code[c];
    if (code == SPACE) return;
    if (code == OTHER) {
        add_other(p, c);
        return;
    }
    int64_t n = p->g->letters++;
    p->packed[n / 4] |= (uint8_t)(code << (n % 4 * 2));
}

/* Both read letters as long as nothing special comes, and return how far they got. */
static const uint8_t *add_plain(Parser *p, const uint8_t *s, const uint8_t *end) {
    int64_t n = p->g->letters;
    for (; n % 4 == 0 && end - s >= 4; n += 4, s += 4) {
        uint8_t a = p->code[s[0]], b = p->code[s[1]], c = p->code[s[2]], d = p->code[s[3]];
        if ((a | b | c | d) > 3) break;
        p->packed[n / 4] = (uint8_t)(a | b << 2 | c << 4 | d << 6);
    }
    p->g->letters = n;
    return s;
}

#if defined(__x86_64__)
#include <immintrin.h>
/* 32 letters packed; those that are none get a bit in *bad. */
__attribute__((target("avx2,bmi"))) static inline uint64_t pack32(__m256i c, uint32_t *bad) {
    /* The only right letter for each value of the lowest 4 bits. Zero fits to
     * none, but for the first value it would: to a space and to a zero byte. */
    const __m256i right = _mm256_setr_epi8(1, 'A', 0, 'C', 'T', 'U', 0, 'G', 0, 0, 0, 0, 0, 0, 0, 0,
                                           1, 'A', 0, 'C', 'T', 'U', 0, 'G', 0, 0, 0, 0, 0, 0, 0, 0);
    const __m256i low_bytes = _mm256_set1_epi32(0x0c080400);
    __m256i upper = _mm256_and_si256(c, _mm256_set1_epi8((char)0xdf));
    __m256i want = _mm256_shuffle_epi8(right, _mm256_and_si256(c, _mm256_set1_epi8(15)));
    *bad = ~(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(upper, want));
    /* bits 1 and 2 of the letter give A C T G = 0 1 2 3; then swap the last two */
    __m256i x = _mm256_and_si256(_mm256_srli_epi16(c, 1), _mm256_set1_epi8(3));
    x = _mm256_xor_si256(x, _mm256_and_si256(_mm256_srli_epi16(x, 1), _mm256_set1_epi8(1)));
    x = _mm256_maddubs_epi16(x, _mm256_set1_epi16(0x0401));
    x = _mm256_madd_epi16(x, _mm256_set1_epi32(0x00100001));
    x = _mm256_shuffle_epi8(x, low_bytes);
    return (uint32_t)_mm256_extract_epi32(x, 0) | (uint64_t)(uint32_t)_mm256_extract_epi32(x, 4) << 32;
}

/* See letters_pack. */
__attribute__((target("avx2,bmi"))) static bool pack_fast(const uint8_t *s, int64_t n, uint8_t *packed) {
    for (int64_t i = 0; i < n; i += 32) {
        uint8_t last[32];
        const uint8_t *from = s + i;
        if (n - i < 32) {
            memset(last, 'A', sizeof last);
            memcpy(last, from, (size_t)(n - i));
            from = last;
        }
        uint32_t bad;
        uint64_t w = pack32(_mm256_loadu_si256((const __m256i *)(const void *)from), &bad);
        for (; bad; bad &= bad - 1) {
            int at = __builtin_ctz(bad);
            if (code_of(from[at]) == SPACE) return false;
            w &= ~(3ull << 2 * at);
        }
        memcpy(packed + i / 4, &w, 8);
    }
    return true;
}

/* 32 letters at once, and on to the next line by itself. */
__attribute__((target("avx2,bmi"))) static const uint8_t *add_fast(Parser *p, const uint8_t *s, const uint8_t *end) {
    int64_t letters = p->g->letters;
    while (end - s >= 33) {
        fetch_ahead(s, 32);
        uint32_t bad;
        uint64_t w = pack32(_mm256_loadu_si256((const __m256i *)s), &bad);
        int n = bad ? __builtin_ctz(bad) : 32;
        if (n < 32) w &= (1ull << 2 * n) - 1;
        uint8_t *to = p->packed + letters / 4;
        int shift = (int)(letters % 4) * 2;
        /* behind the last letter everything is still zero */
        uint64_t moved = *to | w << shift;
        memcpy(to, &moved, 8);
        if (shift) to[8] = (uint8_t)(w >> (64 - shift));
        if (!bad) { /* a branch of its own, so that the processor can go ahead */
            letters += 32;
            s += 32;
            continue;
        }
        letters += n;
        s += n;
        if (*s++ != '\n' || *s == '>') {
            if (s[-1] != '\n') s--;
            break;
        }
    }
    p->g->letters = letters;
    return s;
}

/* 64 characters at once, and line ends in between are just left out: up to
 * the first character that is neither a letter of DNA nor a line end. */
__attribute__((target("avx512f,avx512bw,avx512vbmi2,bmi,popcnt"))) static const uint8_t *add_fastest(Parser *p, const uint8_t *s,
                                                                                                     const uint8_t *end) {
    /* the only right letter for each value of the lowest 4 bits, as in pack32 */
    const __m512i right = _mm512_broadcast_i32x4(_mm_setr_epi8(1, 'A', 0, 'C', 'T', 'U', 0, 'G', 0, 0, 0, 0, 0, 0, 0, 0));
    int64_t letters = p->g->letters;
    uint64_t special = 0;
    for (; !special && end - s >= 64; s += 64) {
        fetch_ahead(s, 64);
        __m512i c = _mm512_loadu_si512(s), want = _mm512_shuffle_epi8(right, _mm512_and_si512(c, _mm512_set1_epi8(15)));
        uint64_t good = _mm512_cmpeq_epi8_mask(_mm512_and_si512(c, _mm512_set1_epi8((char)0xdf)), want);
        special = ~(good | _mm512_cmpeq_epi8_mask(c, _mm512_set1_epi8('\n')) | _mm512_cmpeq_epi8_mask(c, _mm512_set1_epi8('\r')));
        good &= _blsmsk_u64(special); /* those before the special one, which is not good itself */
        /* bits 1 and 2 of the letter give A C T G = 0 1 2 3; then swap the last two */
        __m512i x = _mm512_and_si512(_mm512_srli_epi16(c, 1), _mm512_set1_epi8(3));
        x = _mm512_xor_si512(x, _mm512_and_si512(_mm512_srli_epi16(x, 1), _mm512_set1_epi8(1)));
        x = _mm512_maskz_compress_epi8(good, x);
        x = _mm512_madd_epi16(_mm512_maddubs_epi16(x, _mm512_set1_epi16(0x0401)), _mm512_set1_epi32(0x00100001));
        __m128i packed = _mm512_cvtepi32_epi8(x);
        uint64_t low = (uint64_t)_mm_cvtsi128_si64(packed), high = (uint64_t)_mm_extract_epi64(packed, 1);
        uint8_t *to = p->packed + letters / 4;
        int shift = (int)(letters % 4) * 2;
        /* behind the last letter everything is still zero; >> 1 because shift may be 0 */
        uint64_t moved[2] = {*to | low << shift, high << shift | low >> 1 >> (63 - shift)};
        memcpy(to, moved, 16);
        to[16] = (uint8_t)(high >> 1 >> (63 - shift));
        letters += _mm_popcnt_u64(good);
    }
    p->g->letters = letters;
    return special ? s - 64 + __builtin_ctzll(special) : s;
}
#endif

/* Reads a header line behind its '>' and returns the next line. */
static const uint8_t *add_record(Parser *p, const uint8_t *s, const uint8_t *end) {
    Genome *g = p->g;
    const uint8_t *e = memchr(s, '\n', (size_t)(end - s));
    if (!e) e = end;
    int64_t n = 0;
    while (s + n < e && p->code[s[n]] != SPACE) n++;
    g->rec = grow(g->rec, &p->rec_cap, g->records + 1, sizeof *g->rec);
    Record *r = &g->rec[g->records++];
    *r = (Record){xmalloc((size_t)n + 1), g->letters, 0};
    memcpy(r->name, s, (size_t)n);
    r->name[n] = 0;
    return e < end ? e + 1 : end;
}

static void start(Parser *p, Genome *g, int64_t size) {
    *p = (Parser){.g = g, .level = cpu_level()};
    fill_codes(p->code);
    /* every letter takes at least a byte in the file; untouched pages cost nothing */
    p->packed = xcalloc_large((size_t)(size / 4 + 1 + PACKED_PAD));
    g->packed = g->owner = p->packed;
}

/* The next letters; at least one byte. */
static const uint8_t *add_some(Parser *p, const uint8_t *s, const uint8_t *end) {
    const uint8_t *before = s;
#if defined(__x86_64__)
    if (p->level >= 2 && end - s < 33 && end - s >= 8) { /* the zeros behind the last letters stop it */
        uint8_t last[33 + 32] = {0};
        memcpy(last, s, (size_t)(end - s));
        s += add_fast(p, last, last + sizeof last) - last;
    } else {
        if (p->level >= 4) s = add_fastest(p, s, end);
        s = p->level >= 2 ? add_fast(p, s, end) : add_plain(p, s, end);
    }
#else
    s = add_plain(p, s, end);
#endif
    if (s == before) /* something special: often many in a row */
        do add_letter(p, *s++);
        while (s < end && *s == s[-1] && *s != '>');
    return s;
}

bool fasta_parse(Genome *g, const char *data, int64_t size, const char *path) {
    Parser p;
    start(&p, g, size);
    const uint8_t *begin = (const uint8_t *)data, *s = begin, *end = s + size;
    while (s < end) {
        if (*s == '>' && (s == begin || s[-1] == '\n')) {
            s = add_record(&p, s + 1, end);
            continue;
        }
        if (!g->records && p.code[*s] != SPACE) return fail("%s is not a FASTA file (it must start with '>')", path);
        s = add_some(&p, s, end);
    }
    for (int64_t i = 0; i < g->records; i++) g->rec[i].len = (i + 1 < g->records ? g->rec[i + 1].start : g->letters) - g->rec[i].start;
    return true;
}

bool texts_parse(Genome *g, const char *const *texts, const size_t *sizes, int64_t count) {
    int64_t size = 0;
    for (int64_t i = 0; i < count; i++) {
        size_t n = sizes ? sizes[i] : strlen(texts[i]);
        if (n > (size_t)(INT64_MAX / 2 - size)) return fail("the texts are too long");
        size += (int64_t)n;
    }
    Parser p;
    start(&p, g, size);
    g->rec = xcalloc((size_t)count, sizeof *g->rec);
    for (; g->records < count; g->records++) {
        const uint8_t *s = (const uint8_t *)texts[g->records], *end = s + (sizes ? sizes[g->records] : strlen(texts[g->records]));
        int64_t before = g->letters;
        while (s < end) s = add_some(&p, s, end);
        g->rec[g->records] = (Record){NULL, before, g->letters - before};
    }
    return true;
}

bool letters_pack(const char *text, int64_t n, uint8_t *packed, int level) {
    const uint8_t *s = (const uint8_t *)text;
#if defined(__x86_64__)
    if (level > 1) return pack_fast(s, n, packed);
#endif
    (void)level;
    for (int64_t i = 0; i < n; i++) {
        uint8_t c = code_of(s[i]);
        if (c == SPACE) return false;
        if (i % 4 == 0) packed[i / 4] = 0;
        if (c < 4) packed[i / 4] |= (uint8_t)(c << (i % 4 * 2));
    }
    return true;
}

void letters_codes(const char *text, int64_t n, uint8_t *code) {
    for (int64_t i = 0; i < n; i++) code[i] = code_of((uint8_t)text[i]);
}
