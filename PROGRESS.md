# Progress
Updated: 2026-12-25 (run 13)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: finished (run 13)

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7 reached for 4 errors (2.7 times) and 5 (5.5 times), with 3 it is as fast as without the rule and twice as fast looks impossible (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- Words with two or three errors: what follows from a state of the automaton is listed once and then copied: 60 reads of 5000 letters 600 errors 1483 -> 1282 ms, listing 58 -> 31 per pass.
- `tools/same.py` compares methods for long patterns with many errors; `tools/sweep.py` measures long reads.
- Table of many seeds made in groups, on all threads: two threads, 60 reads of 5000 letters 600 errors in *E. coli* 1147 -> 902 ms, table 36 -> 18 ms for 1.6 million words.
- Listing and looking up words with less waiting, patterns read faster: *E. coli*, 300 reads of 1000 letters 80 errors 50 -> 35 ms, 120 errors 230 -> 162; 100 million letters, the same with 100 errors 1008 -> 885.
- Words with one error listed directly, many seeds sorted roughly before the table is made: 60 reads of 5000 letters 8% errors in *E. coli*, listing, table and scan 120 -> 77 ms.
- Exact parts that their word holds completely are not compared again: *E. coli*, 300 reads of 1000 letters 120 errors, scan 335 -> 163 ms.
- Starts of single hits of long queries without the band: 60 reads of 5000 letters 8% errors, best hits, verifying 65 -> 34 ms.
- Library, one text at a time (`text.c`): patterns of up to 1024 letters have the quick look, too, by sections, and exact costs are only computed where it found something: 100 letters 4 errors, texts of 200 letters without a hit 4.9 -> 0.36 us; 23 letters 3 errors, 2000 letters with a hit 11 -> 3.2.
- With an index, too, cuts that cannot win are left out early: 100,000 letters, 1000 letters 40 errors 135 -> 95 us; 10,000 letters, 1000 letters 200 errors 318 -> 258.
- Unit tests: one per core at a time, shorter, other cases with SEED: 3:50 -> 1:48 minutes.

## Next (at most 10)
- 60 reads of 5000 letters with 12% errors take 1.3 s, 8 passes of 3 million words: listing 0.25 s, tables 0.4, scans 0.4. Fewer or shorter words are the only way left to get much faster.
- `bounds` with the index: the places of exact letters are not in it, but the survivors of a first word could be; only an idea.
- In `bounds`, comparing one query still costs about 20 ns. A hit begins right at the exact letters (or up to 3 letters before the place), so a band of 16 diagonals would do: 32 queries at once in 16-bit lanes instead of 16. Now only 1/3 to 1/5 as many are compared, so it would save less than before.
- The numbers of `LOOK_AGAIN` for AVX2 and SSE come from this Xeon.
- `planes` with exact letters: it computes everything although an NGG stands at only 1 of 16 places; 512 such places side by side would need a band of 2k + 1 diagonals, which was calculated to be 3 times slower than `bounds`.
- Seed scan with SSE and 100 letters 25 errors: 245 ms where 153 are expected (EXPERIMENTS.md, "SSE").
- 1000 patterns with 4 errors take 3 passes; if both strands of a pattern were cut the same way, one table of words that are the smaller of themselves and their reverse complement would halve that (only an idea, perhaps 10-15%).
- `guide-23-k3` with the index on 3.1 billion letters: limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- Lists on all threads were only measured with 2 threads.
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-25, run 13, after 4 commits. Deep checks clean: all tests in both builds, 9 random seeds, clang (gcc-12 is not installed here), all unit tests, data race build, 13 minutes of fuzzing (25,000 runs, 14,000 compared), 28 minutes of `tools/same.py` (16,000 searches, 14 million hits).
- **Helped most:** the trace of a kind of search that no benchmark has, step by step. Reading patterns and listing words took 17 of 50 ms and nobody had looked, because both were small for guides.
- **Hidden costs found:** a division in the condition of a loop over all seeds (the compiler can't take it out when something is written to memory), a counter read back from memory for each place, a loop over letters where the masks are already there.
- **Wasted time:** guessing where memory is slow. Neither reusing it nor better places for the lists gave much; the division above was half of a step and only timing inside of the step showed it.
- **Failures:** none, no wrong hit in any step.
- **Would teach most next:** a machine with more than two threads, a real genome with `tools/human.py`, an AMD processor.
- **Plan:** (1) one pass for both strands of a batch, (2) next letters in the free bits of the index, (3) the numbers of places in genomes with repeats.
