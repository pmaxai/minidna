# Progress
Updated: 2026-12-23 (run 3)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: run 3 is under way

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201
Goals: S1, S2, S3, S4, S6 reached. S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- `starts.c`: all starts of a run of hits in one SIMD pass (6-10 times faster for long patterns). `tools/repeats.c`: a genome with repeats like a real one.
- Shell builds an index in memory once that pays off.
- Seed scan: two bits per word, look-ups fetched ahead, cost model refitted (1000 guides 883 -> 324 ms).
- `tools/sweep.py`: does `auto` pick the fastest method?
- Queries longer than 64 letters are checked by a section of 64; index or scan chosen better.
- Missing positions in a damaged index are noticed.
- Fuzzer compares answers between instructions and methods.
- **Bug fixed:** with AVX2 a space (or zero byte) inside a FASTA line was read as A. New: `unittests/test_fasta.c`.
- Library: `minidna_open_texts` for many short texts; no look at the environment.
- Scan method `nibbles`, the default for few patterns, from SSSE3 on.

## Next (at most 10)
- `nibbles` against `bytes` on a processor with AVX-512 VBMI: only the cost model decides so far, never compared on one machine. Several rounds with whole bytes may beat both.
- Single guide with the index: about half of the look-up is first touches of a freshly mapped file (100m letters, both strands: 4.4 ms, the same again in the shell 2.0).
- `guide-23-k3` with the index on 3.1 billion letters: 44 ms per pattern, limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- Library: a prepared pattern for texts that come one at a time (2.4 us each now).
- `verify.c`: exact costs in many small windows, the largest part of verifying with repeats (1000 patterns of 150 letters: 75 ms).
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-23, run 2, after 17 commits.
- **Helped most:** another processor. Without VBMI single patterns were twice as slow, and the answer (`nibbles`) turned out faster than the VBMI method of run 1. Then measuring many kinds of pattern instead of the four of the benchmark: 100 letters with 10 errors was up to 8 times too slow with an index, unseen until then.
- **Wasted time:** three ideas against waiting for memory (ring of places, single loads for the table, loading all pages at once) that changed nothing; a small program for each idea first would have told so in minutes. One comparison of a native with a portable build.
- **Failures that came back:** none, but the space bug lived since the first version: all tests and the fuzzer ran with one kind of instructions and only looked for crashes. Now they compare.
- **Design:** still fits. Methods and cost model grow; `tools/sweep.py` keeps them honest. Its numbers come from one Xeon again.
- **Would teach most next:** a VBMI machine, then real genomes with their repeats.
- **Plan:** (1) `nibbles` and `bytes` side by side, (2) prepared patterns in the library, (3) starts with SIMD, (4) a larger real genome if one ever becomes available.
