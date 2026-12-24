# Progress
Updated: 2026-12-24 (run 9)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: finished (run 9)

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7 reached for 4 errors (2.7 times) and 5 (5.5 times), with 3 it is as fast as without the rule and twice as fast looks impossible (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- `tools/sweep.py` also measures batches, with and without NGG: `auto` behind in 3 of 61 cases, by 0.4 ms or by noise.
- **`cells.c`**: costs and starts of up to 32 small windows at once; survivors sorted by radix. 61 guides with NGG, 6 errors, 100 million letters: verifying 380 -> 98 ms, sorting 90 -> 25.
- Cost model of the seed scan on processors with VBMI: a place costs 18 ns, not 23.
- **`bounds` with a second look**: other word borders ask again before anything is compared. 64 patterns of 23 letters 6 errors 1.4 -> 1.05 s; 61 guides with NGG in 3.1 billion letters, 5 errors 3.9 -> 3.0 s, 6 errors 26.7 -> 10.4 (with `cells.c`).
- Cost model for processors with slow gathers; `tools/words.sh` repaired (it read the wrong line of the trace). `auto` behind in 0 of 41 cases with AVX-512 and AVX2.
- `bounds` without exact letters, for batches with many errors: 64 patterns of 23 letters 6 errors in 100 million letters 2.8 -> 1.7 s.
- The faster comparison in `rows.c` for every AVX-512.
- **Scan method `bounds`** (`bounds.c`, `scan_bounds.c`): tables of the fewest errors, with prices for shifts, rule out 64 patterns at once at the exact letters. 61 guides with NGG in 3.1 billion letters, 4 errors 5.0 -> 2.8 s, 5 errors 16.0 -> 5.5.
- Words per pass checked with a third cache of 33 MB: the limits of run 7 are right there, too.
- One search with an index no longer estimates a scan first: 100 letters 4 errors in *E. coli* 35 -> 22 us, 1000 letters 40 errors 257 -> 160.

## Next (at most 10)
- `bounds` with the index: the places of exact letters are not in it, but the survivors of a first word could be; only an idea.
- In `bounds`, comparing one query still costs about 20 ns. A hit begins right at the exact letters (or up to 3 letters before the place), so a band of 16 diagonals would do: 32 queries at once in 16-bit lanes instead of 16. Now only 1/3 to 1/5 as many are compared, so it would save less than before.
- `cells.c` only for queries of up to 64 letters: a band would make it fit for 100 and 150 (reads), where `costs.c` does only 8 at once and `starts.c` one hit after the other.
- The numbers of `LOOK_AGAIN` for AVX2 and SSE come from this Xeon.
- One pattern with many errors (23 letters 6 errors) is only 3 times as fast as Sassy, the least of all kinds of search: `lanes` does it.
- 1000 patterns with 4 errors take 3 passes; if both strands of a pattern were cut the same way, one table of words that are the smaller of themselves and their reverse complement would halve that (only an idea, perhaps 10-15%).
- `guide-23-k3` with the index on 3.1 billion letters: limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- Lists on all threads were only measured with 2 threads.
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-24, run 9, after 2 merged branches. Deep checks clean: all tests in both builds, 10 random seeds in each build, clang, 9 minutes of fuzzing (26,000 runs, 15,000 compared), no data races, the same hits as the program of run 8 in every comparison, also in 3.1 billion letters.
- **Helped most:** counting before optimising. The plan was to compare faster; the count showed that 98 of 100 comparisons in `bounds` were for nothing, so a second cheap question saved more than a faster comparison could. The simulation (about 20 minutes with all prices) also found that one price of run 8 was wrong for many errors.
- **Also:** the trace. `windows found` was a `qsort` of 3.6 million entries that took longer than verifying; nobody had looked, because it is small with few hits.
- **Wasted time:** processes writing into one file at the same time (lines mixed up, the search for prices had to run again); three "regressions" that were noise. Repeat before looking for a cause.
- **Failures that came back:** none, no wrong hit in any step.
- **Design:** fits. `verify.c` (400 lines) now has three ways for small windows: `cells.c`, `costs.c` for longer queries, one by one. A band in `cells.c` could replace the second.
- **Would teach most next:** a real genome with `tools/human.py`; more than two threads; an AMD processor.
- **Plan:** (1) `cells.c` with a band for reads, (2) a band of 16 diagonals for comparing in `bounds`, (3) one pattern with many errors, (4) one pass for both strands of a batch, (5) a sample of the genome's words for the cost model.
