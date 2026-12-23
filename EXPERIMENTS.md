# Experiments

| Area | Method | Status | Key numbers | Branch or commit |
|---|---|---|---|---|
| scan | myers64 (one letter at a time, any length) | kept | 100m letters: about 5 ns per letter for up to 64 letters | first commit |
| scan | seeds (words within 0-2 errors of a part, one pass for all patterns) | default for several patterns | ecoli/guide-23-k3 26 -> 0.41 ms, synth100m/read-100-k4 960 -> 1.2 ms | fade534 |
| scan | lanes (Myers on 8 or 16 parts of the text) | kept; `seeds` uses it for many errors | 100m letters, 20 letters 5 errors: 520 -> 60 ms; 1000 letters 200 errors: 4400 -> 670 ms (the message of 0a8c89e says 220 -> 47 ms; the 220 was never measured) | 0a8c89e |
| scan | nibbles (two-letter tables in 1-8 rounds of 8 word groups, 16-64 bytes at a time, from SSSE3 on; plain C: 64-bit groups) | default for few patterns | Xeon 2.8 GHz without VBMI, 100m letters, one pattern: 23 letters 3 errors 25 -> 9.8 ms (AVX2 51 -> 16, SSSE3 64 -> 24, plain 64 -> 28); 100 letters 4 errors 12 -> 4.4 ms; ten patterns: 54 -> 96 ms | exp/scan-nibbles |
| scan | nibbles, several patterns with exact parts in one pass (up to 256 words) | default | 100m letters, ten patterns: 100 letters 4 errors 9.0 -> 7.7 ms (AVX2 17 -> 8.2), 50 letters 2 errors 16 -> 7.0 ms (AVX2 26 -> 8.1). With 600 words the groups are full: 30 patterns 13 -> 14 ms | exp/scan-nibbles-joint |
| scan | seeds: letters loaded one by one instead of gathered, steps above 16 | default | 14 letters at every 20th position: AVX-512 9.9 -> 5.5 ms, AVX2 19.8 -> 11.7. The same for looking up the table: AVX2, step 1, 118 -> 185 ms, dropped | exp/scan-nibbles-joint |
| library | many short texts as one genome (`minidna_open_texts`) | default | 200 letters: 7.9 us one by one -> 0.1-0.2 us each in thousands; one by one 2.4 us without `getenv` and needless cost estimates | b8de74a |
| library | a prepared pattern for texts that come one at a time: packed on the stack, one look with 16 pieces at once, exact costs only where that finds something | default (`minidna_search_letters`) | 23 letters 3 errors, texts of 30, 200, 2000 letters: 2.4, 2.7, 4.7 -> 0.32, 0.44, 2.0 us | see git log |
| scan | triples (tables of three letters with AVX-512 VBMI, 4 look-ups per round instead of the 6 of `nibbles`, several patterns with errors in a pass; places written with VBMI2 compress) | default for few patterns on such processors | Xeon 2.1 GHz with VBMI, 100m letters, both strands, one pattern: 23 letters 3 errors 24 -> 11 ms, 50 letters 5 errors 13.6 -> 6.8, 100 letters 10 errors 20 -> 9.4, 150 letters 15 errors 27 -> 11 | exp/scan-triples |
| scan | fetching 2 KB ahead in all filters: the processor's own fetching stops at every 4 KB page | default | `triples` with 2 rounds 5.3 -> 2.6 ms per 100m letters, seeds at every 16th letter 4.5 -> 3.0 | exp/scan-triples |
| scan | choosing: a known faster method limits the search for word shapes; the same cut for queries of the same length | default | ecoli/long-1000-k40 choosing 0.98 -> 0.35 ms, ecoli/guide-23-k3 0.20 -> 0.02 | exp/scan-triples |
| check | words at a place written down before comparing, without a branch (`scan_few.c`) | default | 23 letters 3 errors, looking up 5.2 -> 4.1 ms, 6 queries 16 -> 12.5 | exp/scan-triples |
| scan | bytes (three table lookups for whole bytes, 64 at a time, AVX-512 VBMI) | dropped | needs the same processor as `triples` and was never the best in 32 kinds of pattern (28 letters 2 errors, 5 patterns: 29 against 12 ms). Against `nibbles`: about equal with errors, 3 times slower with exact parts | removed in exp/scan-triples |
| index | words (sorted positions of every 4th word, table of the first 4-14 letters) | default | synth100m/read-100-k4 0.25 ms, guide-23-k3 1.9 ms; 1.2 bytes per letter | see git log |
| index | building: one counting sort -> two steps with 1024 buckets | default | 100m letters 1.3 -> 0.26 s, 3100m letters 94 -> 21 s | see git log |
| check | comparing with fewer steps on level 4 (`rows.c`): masks picked by mask registers, no cost until it can be low enough, then from a population count (Hyyrö 2003); letters gathered 29 at a time | default | 23 letters 3 errors per place: 15.9 -> 9.5 ns, one query 13.8 -> 7.8; 50 letters 43 -> 32; 100m letters: 200 guides 160 -> 143 ms, with index 10 guides 22 -> 19 | see git log |
| index | time per place measured again for each kind of processor (it was one number, 40 ns; now 24-50) | default | 100m letters with repeats, 10 guides: index used instead of the scan, 52 -> 35 ms | see git log |
| fasta | 64 characters at once, line ends taken out with byte compress (AVX-512 VBMI2); 2 KB fetched ahead; result in large pages | default | 100m letters, lines of 80: 39 -> 22 ms (AVX2, fetching ahead and large pages only: 43 -> 30), ecoli 1.6 -> 0.9 | see git log |
| packing | 2 bits per letter, list of runs for other letters | default (the only one) | 0.25 bytes per letter | stage 4 |
| check | candidates one by one -> 16 or 8 at once with SIMD | default | ecoli/batch-23-k3 scan 21 -> 14 ms (single runs, noisy) | see git log |
| index | open words: a word ends where its part ends, instead of all 4^n ways to go on | default | synth100m/guide-23-k3 56,154 -> 4,605 words for the same places; time within the noise | see git log |
| check | second cache line of a place fetched ahead, too | default | 3100m/guide-23-k3 index 57 -> 44 ms per pattern, synth100m 1.29 -> 1.19 | see git log |
| check | queries longer than 64 letters: compare a section of 64 around the seed, 8 at a time, instead of all in verify.c (up to 20 errors) | default | 100m letters with index: 5 of 100 letters 10 errors 58 -> 14 ms, 30 of them 316 -> 39, 3 of 200 letters 20 errors 113 -> 15; scan 48 -> 36, 51 -> 44, 36 -> 29 | see git log |
| index | giving up early when the scan is faster, no scan next to the index without need | default | ecoli, 200 guides with an index file 19.8 -> 15 ms | see git log |
| scan | cost model for `nibbles`: words, their chance and the number of parts; more buckets for many words | default | `tools/sweep.py`: `auto` within 15% of the best method in 62 of 64 cases (32 kinds of pattern, AVX-512 and AVX2) | see git log |
| verify | start of a hit: a short loop for patterns up to 64 letters | default | 2 million hits of 23 letters 767 -> 555 ms | see git log |
| verify | starts of a run of neighbouring hits in one pass: a band of the distance table with (cost, start) in one number, 8-128 cells of an antidiagonal at a time (Sellers 1980), from SSSE3 on | default | 100m letters with repeats (`tools/repeats.c`), `--all`, verifying: 1000 patterns of 150 letters 6 errors 240 -> 105 ms, 200 of 100 letters 10 errors 137 -> 38, 1000 guides 58 -> 45; for 1 or 2 ends of a short pattern the old way stays | see git log |
| verify | exact costs of windows of queries of 65-256 letters, 8 at once, from AVX2 on | default | same genome, 1000 patterns of 150 letters 6 errors, costs only 76 -> 30 ms, with starts 105 -> 62 | see git log |
| verify | longer queries: first the sum of the best costs of all sections of 64 letters, each somewhere in the window, 8 at once; more than k: no hit | default | same genome, 100 patterns of 1000 letters 40 errors 156 -> 19 ms (88 of 7000 windows have a hit) | see git log |
| scan | seeds: every word marks two bits of one entry of the table (blocked Bloom filter) | default | 100m letters, 200 guides 168 -> 132 ms, 1000 guides 816 -> 646, ecoli/200 guides 16.4 -> 14.0; SSSE3 and plain C about the same as before. Smaller tables (16 or 8 bits per word) and larger ones (64) no better | exp/scan-seeds-two-bits |
| scan | seeds: buckets and seeds of a whole block fetched ahead | default | 1000 guides 646 -> 554 ms, 200 guides 132 -> 125 | exp/scan-seeds-two-bits |
| scan | seeds: cost model refitted from 60 measurements (table up to 130,000 words nearly free, then dear) | default | 1000 guides 554 -> 324 ms, 20 patterns of 100 letters with 10 errors 59 -> 29 | exp/scan-seeds-two-bits |
| shell | an index in memory once the searches have taken as long as building it | default | 100m letters, 200 guides one after the other 4.2 -> 1.5 s; one search then 19 -> 2 ms | see git log |
| check | waiting places as a ring, so that loading goes on while comparing | dropped | within the noise (3100m/guide-23-k3 443 -> 442 ms for 10 patterns) | not committed |
| check | separate loop when all 16 candidates are of one query | kept | within the noise (index 0.87 -> 0.80 ms on ecoli/guide) | see git log |

Status is one of: default, kept, dropped, returned, in progress.

## Ideas

Starting points, not a plan.

- **scan:** Myers' bit-parallel algorithm on 4 or 8 parts of the text at once with AVX2 / AVX-512 (Sassy, Beeloo & Groot Koerkamp 2025); both strands in one pass; many patterns at once, one per SIMD lane; only the rows that can still reach k (Ukkonen's band); a cheap filter that skips most of the text (q-gram counts, shift-and on a part of the pattern) and checks only what is left; comparing packed letters 32 or 64 at a time; Hamming distance first.
- **index:** a pattern with k errors, cut into k+1 pieces, has one piece without any error (pigeonhole), so look the pieces up and check around them; sorted positions of k-mers with direct addressing by the first 12 letters; only every n-th position (then pieces must be longer); minimizers; suffix array or FM-index with search schemes for errors inside the pieces; pieces chosen by how rare they are; a bit table that only says "not here".
- **packing:** 2 bits per letter with a list of N ranges; two bit planes, which may suit bit-parallel comparing better.
- **unusual:** generating machine code for one pattern; an automaton for all patterns together; letting the index answer how many candidates a pattern has and choosing index or scan from that.

- **check:** begin at the known word instead of at the start of the window (about 15 instead of 27 steps); a filter with popcount before Myers.
- **library:** `minidna_search_letters` does everything one by one for patterns above 64 letters; its lanes could be set up once in `minidna_prepare`.
- **nibbles on ARM:** `vqtbl1q_u8` does the same as the SSSE3 shuffle; not written because it can't be tested here.
- **index:** delta-coded positions (about 3 instead of 4 bytes).
- **both strands:** the minus strand doubles the seeds; canonical words could halve them again.

## Details

- **Goal S5 on *E. coli*.** `guide-23-k3` 20 times faster than Sassy would be about 0.18-0.21 ms per pattern, 1.8-2.1 ms for the whole run. An empty static program, started by `tests/bench.py` in the same way, already takes 1.8-2.0 ms (`--bin` with a program that only returns). So this is impossible for a new process per run on this machine. The search itself takes 0.13 ms per pattern (`MINIDNA_TRACE=1`). On 100 million letters the goal is reached (100 times faster).
- **Goal S6.** `tests/bench.py --human` cannot finish on this machine: the program that makes the patterns (`tests/gen.c`) needs 6.2 GB and is killed next to the rest. Measured by hand with files from the same generator: `read-100-k4` 2 ms per pattern, `guide-23-k3` 90 ms, `long-1000-k40` 12 ms (index, warm cache), 220 MB to 1.7 GB resident, all of it the mapped file; packing with the index 25 s and 4.0 GB.
- **Why seeds win.** A guide with 3 errors has about 150 words of 11 letters (both halves with at most one error), of 4 million possible ones. So the scan is one table lookup per 1, 2 or 4 letters, and by chance only 1 of 27,000 places has to be compared. With longer parts only every 8th to 64th letter is read. Wu & Manber 1992, Navarro & Raffinot 2002 (pigeonhole with errors in the parts).
- **Leading extra letters** of a part are never listed: they can be counted as belonging to the part before. That saves only 4% of the words (1583 -> 1523 for 10 guides, 11 letters, step 1).
- **Limits of `bytes`** (dropped). 8 groups of words are few: 10 guides in one pass would let nearly everything pass, so each pattern gets its own pass over 8 KB blocks, which costs 2.5 ms per 100 million letters. With many words (60 letters, 10 errors) 93% of the positions pass, so it is only used up to 2200 words. Reading 25 MB from a mapped file costs about 5 of the 12 ms. Processors without VBMI have no fast table with 256 entries; a version with half bytes was not tried because one error changes most values of a half byte.
- **Rounds of `nibbles`.** Half a byte says little when many words share a group, but one more round of 8 groups costs only 6 shuffles for 64 bytes. Places that pass by chance for 23 letters and 3 errors (461 words) with 1, 2, 4, 8 rounds: 28, 8, 2.5, 0.7%. The best number is calculated for each pattern. The loop that writes down the places must not guess how many there are: that alone made AVX2 twice as fast (30 -> 16 ms).
- **How many places pass with `triples`** before the words are known: ln(share) is close to linear in the logarithms of the number of words, of parts and of the chance of a word; fitted to 213 sets, mostly right within a factor of 1.6. With this several queries share a pass whenever that is cheaper.
- **AVX2 gather is slow** on the Xeon of run 2 (probably the fix for the "Downfall" bug): for steps above 16 the seed scan was slower with AVX2 than in plain C (22 against 15 ms).
- **Checking index positions.** Comparing the word at every position from the index costs 8% of the lookup time on synth100m/guide-23-k3 (20.1 -> 21.8 ms for 10 patterns), nothing measurable on ecoli. Kept, because damage would otherwise lose hits.
- **Many patterns in groups** (only calculated): one table for 200 guides costs 2-3 ns per position, a small one for 10 guides 0.7 ns. So 20 groups would be slower than one.
- **Number of parts.** Trying all (up to 101) took 5 ms for 1000 letters; trying only the last few made 100 errors much worse (21,144 -> 388,657 words). Now: the last 4, and those where all parts have 1 or 2 errors.
- **Reading ahead.** For few places in a mapped file `MADV_RANDOM` helps (3100m/read-100-k4: 20 -> 10 ms warm); for a million places it makes the first run 7 times slower (4 -> 30 s). So it depends on the number of places.
- **Pages limit the index on large genomes.** Reading 5 million random places of 775 MB, fetched ahead: 18 ns each from the mapped file, 6.3 ns from memory with 2 MB pages. The kernel (6.18, ext4) did not map the file with large pages, whatever was asked with `madvise`. Copying the letters into large pages takes about 0.2 s, so it could only pay off in `shell` or the library: about 12 of 44 ns per place.
- **`MADV_POPULATE_READ`** for files up to 64 MB, against page faults: no difference (ecoli, 6 kinds of search). Dropped.
- **MADV_HUGEPAGE** for the index arrays while building was measured only together with the two-step sort.

