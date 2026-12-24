# Progress
Updated: 2026-12-24 (run 7)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: finished (run 7)

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7: twice as fast with 4 errors, 1.4 times with 5, not with 3 (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- One search with an index no longer estimates a scan first: 100 letters 4 errors in *E. coli* 35 -> 22 us, 1000 letters 40 errors 257 -> 160.
- Fewer passes over the genome with very many words: 61 guides with NGG, 5 errors in 3.1 billion letters 13 -> 9.9 s.
- Lists and tables of the seed scan on all threads; `seeds.c` split into `cuts.c` (cutting, cost model) and `seeds.c` (listing).
- Words before their part in the scan, too (`choose_skip_plain`): 200 patterns of 20 letters 2 errors in 3.1 billion letters 2.37 -> 1.82 s.
- Exact letters in `minidna_search_letters` without the slow way: 2.3 -> 0.23 us for 30 letters.
- **Enough exact letters are looked for alone** (`Cut.exact_only`): patterns with 8 to 20 of them 4 to 30 times as fast, with and without index.
- **Index: words may begin before their part** (`choose_skip_open`): 61 guides with 2 errors in 3.1 billion letters 878 -> 180 ms, one guide with 4 errors 530 -> 150. `MINIDNA_INDEX=always` for tests.
- **Words next to exact letters are only looked up where these stand** (`anchors.c`): 61 guides with NGG in 3.1 billion letters, 4 errors 5.3 -> 2.5 s, 5 errors 18.2 -> 10.3.
- **Stage 10: `--exact-start`, `--exact-end`** (`starts.c`: the band of costs and starts, where a start is only free behind the exact letters; also in the library and with `--align`).
- The first look at places loads with gathers (AVX-512), seeds take 8 or 4 bytes instead of 16: 1000 guides 209 -> 192 ms and 39 -> 32 MB.

## Next (at most 10)
- `--exact-end` with 5 errors is 1.4 times as fast as without, the goal is 2 (EXPERIMENTS.md, "Goal S7").
- 1000 patterns with 4 errors take 3 passes; if both strands of a pattern were cut the same way, one table of words that are the smaller of themselves and their reverse complement would halve that (only an idea, perhaps 10-15%).
- On a processor with slow gathers (`gather_data_sampling` says "Mitigation"): does the measurement in `word_filter_delay` lead to the right choices? `tools/sweep.py` with the portable build and avx2,avx512.
- 1000 letters 200 errors in 10,000: two thirds of the time are the starts of 278 hits (`starts.c`); level with Edlib. 1000 letters 40 errors: a quarter is choosing (`cuts.c`).
- `guide-23-k3` with the index on 3.1 billion letters: about 9 ms per pattern and strand, limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- The 6 million words per pass (`passes_for`) and lists on all threads were only measured with 2 threads and a very large third cache.
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-24, run 7, after 11 commits. Deep checks clean: all tests in both builds, 13 random seeds in the fast and 10 in the checking build, 20 minutes of fuzzing (60,000 runs, 35,000 compared), 1100 random searches compared with the program of run 6 (218 million hits), no data races.
- **Helped most:** asking why the index did not gain from exact letters. The answer had nothing to do with exact letters: of the four offsets a word can have, one lost three letters of its part, and nearly all places came from it. Letting words begin before their part made most index searches 2 to 5 times as fast, and helped the scan, too.
- **Then:** counting instead of guessing. 400,000 compared places of which 200,000 were known already; 1100 word counts per choice, nearly all of them the same; 4 passes over the genome where one does.
- **Wasted time:** a comparison against a file that did not exist (every program gave the same error, "0 differences"): a check has to look at exit codes and at the number of hits. Measuring while the machine was disturbed: look at Edlib's and Sassy's times first.
- **Failures that came back:** speed-ups for large genomes that made choosing slower for short texts (`tools/compare.py` showed it). Measure single searches in `shell`, too, after every change to the cost model.
- **Design:** the public tests hardly ever reach the index, because their genomes are small. `MINIDNA_INDEX=always` closes that; it found a word without letters at once. `scan_seeds.c` and `cuts.c` (330 lines each) are fine.
- **Would teach most next:** a real genome with `tools/human.py`, more than two threads, a processor with a small third cache (this one has 260 MB; the 6 million words per pass were only measured here).
- **Plan:** (1) words per pass on a smaller cache, (2) one pass for both strands of a batch, (3) places by chance in genomes with repeats (a sample of the genome's words), (4) next letters of a word in the free bits of the index, for long parts, (5) 5 errors with the rule.
