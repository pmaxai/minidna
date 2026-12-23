# Progress
Updated: 2026-12-24 (run 7)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: run 7 is working (see "Current task")

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7 (new, 2026-12-23): twice as fast with 4 errors, 1.7 times with 5, not with 3 (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
Exact letters (`--exact-end`) with an index: words without errors in the exact letters (`seeds.c`).

## Done (latest 10, newest first)
- **Index: words may begin before their part** (`choose_skip_open`): 61 guides with 2 errors in 3.1 billion letters 878 -> 180 ms, one guide with 4 errors 530 -> 150. `MINIDNA_INDEX=always` for tests.
- **Words next to exact letters are only looked up where these stand** (`anchors.c`): 61 guides with NGG in 3.1 billion letters, 4 errors 5.3 -> 2.5 s, 5 errors 18.2 -> 10.3.
- **Stage 10: `--exact-start`, `--exact-end`** (`starts.c`: the band of costs and starts, where a start is only free behind the exact letters; also in the library and with `--align`).
- The first look at places loads with gathers (AVX-512), seeds take 8 or 4 bytes instead of 16: 1000 guides 209 -> 192 ms and 39 -> 32 MB.
- Patterns with N and the like are cut better: 61 guides with NGG, 4 errors 302 -> 189 ms.
- **Parts with up to 3 errors**: searches with 27-30% errors 2-3 times as fast (1000 letters 270 errors 887 -> 364 ms, 100 letters 28 errors 240 -> 95).
- **A word's own errors are taken off the limit of the letters next to it** (`Seed.errors`): searches with many errors up to twice as fast (300 patterns of 100 letters 20 errors 4.3 -> 2.2 s).
- `ranks.c`: words looked up by rank instead of a hash: 1000 guides 285 -> 254 ms, with 4 errors 5.1 -> 3.1 s.
- Seed scan: no second pass over the genome for a few hundred words left over: 1000 guides 309 -> 276 ms.
- Checking places with AVX2 (`sections.c`, `rows_template.h`): two short vectors in turns, 1000 guides 415 -> 376 ms, 60 letters 5 errors 587 -> 498.

## Next (at most 10)
- `--exact-end` with an index: words next to exact letters are not used there, only the usual cut (`find_index.c`). For 2 and 3 errors in 3.1 billion letters this could beat the scan.
- `--exact-end` with 5 errors is 1.7 times as fast as without, the goal is 2 (EXPERIMENTS.md, "Goal S7").
- `minidna_search_letters` with exact letters takes the slow way (`text.c`).
- 1000 patterns with 4 errors take 4 passes; if both strands of a pattern were cut the same way, one table of words that are the smaller of themselves and their reverse complement would halve that (only an idea, perhaps 15-20%).
- On a processor with slow gathers (`gather_data_sampling` says "Mitigation"): does the measurement in `word_filter_delay` lead to the right choices? `tools/sweep.py` with the portable build and avx2,avx512.
- 1000 letters 200 errors in 10,000: two thirds of the time are the starts of 278 hits (`starts.c`); Edlib is 1.2 times faster there on some machines.
- `guide-23-k3` with the index on 3.1 billion letters: 37 ms per pattern, limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-23, run 6, after 11 commits. Deep checks clean: all tests in both builds, 20 random seeds in both, 16 minutes of fuzzing (59,000 runs, 35,000 compared), about 9,000 comparisons with the program of run 5 on 90 million hits, no data races.
- **Helped most:** looking at the trace of a large search instead of the usual benchmarks: a whole second pass for 313 words had been there since run 4. And asking what is already known but not used: a word tells how many errors its part has, an exact letter where a hit can be. Both gave more than any faster loop.
- **Wasted time:** two versions of the rank lookup with gathers (slower: 8 loads wait for the slowest one, and nothing is fetched ahead), and smaller seeds for speed (they only save memory). Each time the caches were blamed before the loops had been measured. A sweep over 90 shapes with 5 errors ran into the time limit.
- **Failures that came back:** cost models. A cheaper step makes old estimates wrong elsewhere (the quick estimate for many parts, the index in genomes larger than the caches). Comparing expected and real time for 16 kinds of search after each change found all of them.
- **Design:** `seeds.c` (473 lines) and `scan_seeds.c` (327) hold most of the ideas; the next larger one should first move the cutting out of `seeds.c`.
- `main` got commits from another session during this run (tools/human.py; stage 10 in SPEC.md and tests/). Fetch before every push, and read SPEC.md again when it changed.
- **Would teach most next:** `tools/human.py` on a real genome (not from here: it downloads), and a processor without AVX-512.
- **Plan:** (1) exact letters in the index and in short texts, (2) 5 errors with the rule, (3) one pass for both strands of a batch, (4) starts of long queries with many errors.
