# Progress
Updated: 2026-12-24 (run 11)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: run 12, see "Current task"

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7 reached for 4 errors (2.7 times) and 5 (5.5 times), with 3 it is as fast as without the rule and twice as fast looks impossible (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- Exact parts that their word holds completely are not compared again: *E. coli*, 300 reads of 1000 letters 120 errors, scan 335 -> 163 ms.
- Starts of single hits of long queries without the band: 60 reads of 5000 letters 8% errors, best hits, verifying 65 -> 34 ms.
- Library, one text at a time (`text.c`): patterns of up to 1024 letters have the quick look, too, by sections, and exact costs are only computed where it found something: 100 letters 4 errors, texts of 200 letters without a hit 4.9 -> 0.36 us; 23 letters 3 errors, 2000 letters with a hit 11 -> 3.2.
- With an index, too, cuts that cannot win are left out early: 100,000 letters, 1000 letters 40 errors 135 -> 95 us; 10,000 letters, 1000 letters 200 errors 318 -> 258.
- Unit tests: one per core at a time, shorter, other cases with SEED: 3:50 -> 1:48 minutes.
- Many hits on several threads: verifying as a pipeline, survivors collected on all threads. Two threads, 32 patterns of 16 letters 4 errors (3.3 million hits) 706 -> 614 ms in all, verifying 364 -> 267.
- Two threads: a new thread begins on another processor, and `planes` shares out queries, too: 10 million letters, 300 letters 80 errors 11.3 -> 6.6 ms, 6000 letters 1700 errors 197 -> 101.
- Choosing a method for many errors takes a third of the time: 30,000 letters, 300 letters 60 errors with an index 259 -> 189 us.
- `planes` for queries of up to 16384 letters: 10 million letters, 6000 letters 1700 errors 612 -> 199 ms. `lanes` stays: up to 4 times faster for long queries in short genomes.
- In short genomes (up to 0.5 million letters) `planes` may use narrower vectors, and `nibbles` is no longer overcharged: 0.4 million letters in memory, 23 letters 3 errors 128 -> 59 us.
- Windows of all queries put in order by merging sorted runs: 200 patterns of 20 letters 5 errors 147 -> 44 ms.
- **Scan method `planes`** (`planes.c`, `scan_planes.c`, `scan_letters.c`): the distance table with one bit per lane, 512 pieces of the genome at once. 3 to 5 times as fast as `lanes`: 100 million letters, 23 letters 6 errors 54 -> 22 ms, 100 letters 25 errors 86 -> 46, 64 patterns of 23 letters 6 errors 1.8 -> 1.15 s.

## Next (at most 10)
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
2026-12-24, run 11, after 9 commits. Deep checks: all tests in both builds, 10 random seeds in each build, clang, data race build. Fuzzing found one mistake of this run (below); after the fix 19 minutes (43,000 runs, 25,000 compared) without one.
- **Helped most:** asking what does *not* get faster. Two threads gave nothing for whole kinds of search: one task for all queries, new threads waiting on the wrong processor, hits handed on by one thread. All three were cheap to fix. And measuring the choice itself: it took longer than the search it was for.
- **A lower bound beats a faster estimate:** most cuts that were calculated could never win, and one line of arithmetic shows it. Comparing old and new choices in 150,000 random cases made sure that nothing else changed.
- **Wasted time:** an hour on searches that sometimes took 18 instead of 7 us. It was the processor (EXPERIMENTS.md, "Wide vectors after a pause"); one test with pauses would have shown it at once. Twice I fooled myself with wrong instruments.
- **Failure:** `planes` divided by zero in an empty genome, pushed for an hour, only with `MINIDNA_SCAN=planes`. The fuzzer found it within minutes, so: a minute of fuzzing before every push that changes the search. `test_search.c` now has empty genomes.
- **Design:** `lanes` must stay (up to 4 times faster for long queries in short genomes); the plan to remove it is dropped.
- **Would teach most next:** a machine with more than two threads, a real genome with `tools/human.py`, an AMD processor.
- **Plan:** (1) one pass for both strands of a batch, (2) next letters in the free bits of the index, (3) sharing the first rows of `planes` only if large batches with many errors matter, (4) printing on another thread (half of the serial part with millions of hits).
