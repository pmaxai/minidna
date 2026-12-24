# Progress
Updated: 2026-12-24 (run 11)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: run 11 is going on

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7 reached for 4 errors (2.7 times) and 5 (5.5 times), with 3 it is as fast as without the rule and twice as fast looks impossible (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- Many hits on several threads: verifying as a pipeline, survivors collected on all threads. Two threads, 32 patterns of 16 letters 4 errors (3.3 million hits) 706 -> 614 ms in all, verifying 364 -> 267.
- Two threads: a new thread begins on another processor, and `planes` shares out queries, too: 10 million letters, 300 letters 80 errors 11.3 -> 6.6 ms, 6000 letters 1700 errors 197 -> 101.
- Choosing a method for many errors takes a third of the time: 30,000 letters, 300 letters 60 errors with an index 259 -> 189 us.
- `planes` for queries of up to 16384 letters: 10 million letters, 6000 letters 1700 errors 612 -> 199 ms. `lanes` stays: up to 4 times faster for long queries in short genomes.
- In short genomes (up to 0.5 million letters) `planes` may use narrower vectors, and `nibbles` is no longer overcharged: 0.4 million letters in memory, 23 letters 3 errors 128 -> 59 us.
- Windows of all queries put in order by merging sorted runs: 200 patterns of 20 letters 5 errors 147 -> 44 ms.
- **Scan method `planes`** (`planes.c`, `scan_planes.c`, `scan_letters.c`): the distance table with one bit per lane, 512 pieces of the genome at once. 3 to 5 times as fast as `lanes`: 100 million letters, 23 letters 6 errors 54 -> 22 ms, 100 letters 25 errors 86 -> 46, 64 patterns of 23 letters 6 errors 1.8 -> 1.15 s.
- `--align`: furthest letters per number of errors instead of a table: 114,000 hits of 80 letters 5 errors 473 -> 60 ms.
- Output: 227,000 hits printed in 4 instead of 18 ms.
- **`cells.c` only computes a band**, for up to 1024 letters: 1000 patterns of 150 letters 6 errors, verifying 102 -> 44 ms.

## Next (at most 10)
- `bounds` with the index: the places of exact letters are not in it, but the survivors of a first word could be; only an idea.
- In `bounds`, comparing one query still costs about 20 ns. A hit begins right at the exact letters (or up to 3 letters before the place), so a band of 16 diagonals would do: 32 queries at once in 16-bit lanes instead of 16. Now only 1/3 to 1/5 as many are compared, so it would save less than before.
- The numbers of `LOOK_AGAIN` for AVX2 and SSE come from this Xeon.
- `planes` with exact letters: it computes everything although an NGG stands at only 1 of 16 places; 512 such places side by side would need a band of 2k + 1 diagonals, which was calculated to be 3 times slower than `bounds`.
- Seed scan with SSE and 100 letters 25 errors: 245 ms where 153 are expected (EXPERIMENTS.md, "SSE").
- 1000 letters 200 errors in 10,000 letters with an index: 0.30 ms instead of 0.23 without, because choosing takes longer.
- 1000 patterns with 4 errors take 3 passes; if both strands of a pattern were cut the same way, one table of words that are the smaller of themselves and their reverse complement would halve that (only an idea, perhaps 10-15%).
- `guide-23-k3` with the index on 3.1 billion letters: limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- Lists on all threads were only measured with 2 threads.
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-24, run 10, after 9 commits and 2 merged branches. Deep checks clean: all tests in both builds, 10 or more random seeds in each build, clang, 19 minutes of fuzzing (46,000 runs, 27,000 compared), no wrong hit in what was merged; `tools/compare.py` faster in all 30 searches, `tools/sweep.py` `auto` behind in 1 of 61 cases by 22%.
- **Helped most:** counting steps per cell before writing code. Myers' algorithm on 32 lanes does 26 cells per step, one bit per lane 70; a prototype of 40 lines confirmed it in ten minutes. The oldest way (compute everything) is now faster than seeds for many errors.
- **Also:** asking what is in a number. "Verified" contained 18 ms of printing; the time of `planes` for one pattern was half loading from memory.
- **Wasted time:** three commands that ran into the time limit (the unit tests take 3.5 minutes now, all tests in both builds 5).
- **Failures:** one, before the merge: leaving out rows of `planes` looked only at the new last row and lost hits (300 letters, 60 errors). Comparing the hits of every method after each measurement found it at once; the random tests then got the method, too. A clone can be shallow (`git fetch --unshallow`): then main looks rewritten.
- **Regression found late:** one search in 10,000 letters got 1 us slower by choosing twice. `tools/compare.py` again showed it; run it after every change to the cost model.
- **Design:** fits. `lanes` is only left for queries above 2048 letters and very short genomes; if `planes` learned those, 450 lines could go.
- A remote branch `tmp-sort` was pushed by mistake; it is merged and means nothing.
- **Would teach most next:** a real genome with `tools/human.py`; more than two threads; an AMD processor.
- **Plan:** (1) `planes` instead of `lanes` everywhere, (2) one pass for both strands of a batch, (3) a sample of the genome's words for the cost model, (4) next letters in the free bits of the index, (5) faster unit tests.
