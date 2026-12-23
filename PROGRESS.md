# Progress
Updated: 2026-12-23 (run 6)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: run 6 is working on "Next"; everything pushed is complete

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7 (new, 2026-12-23): twice as fast with 4 errors, 1.7 times with 5, not with 3 (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- **Words next to exact letters are only looked up where these stand** (`anchors.c`): 61 guides with NGG in 3.1 billion letters, 4 errors 5.3 -> 2.5 s, 5 errors 18.2 -> 10.3.
- **Stage 10: `--exact-start`, `--exact-end`** (`starts.c`: the band of costs and starts, where a start is only free behind the exact letters; also in the library and with `--align`).
- The first look at places loads with gathers (AVX-512), seeds take 8 or 4 bytes instead of 16: 1000 guides 209 -> 192 ms and 39 -> 32 MB.
- Patterns with N and the like are cut better: 61 guides with NGG, 4 errors 302 -> 189 ms.
- **Parts with up to 3 errors**: searches with 27-30% errors 2-3 times as fast (1000 letters 270 errors 887 -> 364 ms, 100 letters 28 errors 240 -> 95).
- **A word's own errors are taken off the limit of the letters next to it** (`Seed.errors`): searches with many errors up to twice as fast (300 patterns of 100 letters 20 errors 4.3 -> 2.2 s).
- `ranks.c`: words looked up by rank instead of a hash: 1000 guides 285 -> 254 ms, with 4 errors 5.1 -> 3.1 s.
- Seed scan: no second pass over the genome for a few hundred words left over: 1000 guides 309 -> 276 ms.
- Checking places with AVX2 (`sections.c`, `rows_template.h`): two short vectors in turns, 1000 guides 415 -> 376 ms, 60 letters 5 errors 587 -> 498.
- `costs.c` with vectors of the processor's own size: verifying with AVX2 40 -> 33 ms.

## Next (at most 10)
- On a processor with slow gathers (`gather_data_sampling` says "Mitigation"): does the measurement in `word_filter_delay` lead to the right choices? `tools/sweep.py` with the portable build and avx2,avx512.
- 100 letters with 25 errors is the case with the smallest lead over Sassy (2 times). `seeds` and `lanes` take about the same time there.
- 1000 letters 200 errors in 10,000: two thirds of the time are the starts of 278 hits (`starts.c`).
- `guide-23-k3` with the index on 3.1 billion letters: 37 ms per pattern, limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-23, run 5, after 5 commits. Deep checks clean: all tests in both builds, 10 random seeds in both, 10 minutes of fuzzing (30,000 runs, 17,700 compared), and 6 kinds of pattern with many errors in 100 million letters against the program of run 4 with three kinds of instructions.
- **Helped most:** asking what limits a loop: how many steps there are, or that each waits for the one before. A small test program for one loop showed the possible gain before anything was rewritten. And reading the assembly: gcc's slow code for long vectors had been there since run 1, on the most common processors.
- **Wasted time:** little. The first try with short vectors in `rows_template.h` gave nothing and was dropped too early: gprof showed later that half of the time was spent there, and the vectors only had to take their steps in turns. Measure the share of a loop first, then decide.
- **Failures that came back:** cost models again. A faster `lanes` moved two choices to the wrong side; a hit that only one method was charged for made another one worse. `tools/sweep.py`: 0 of 82 cases behind, and 7 in a second run after a last change of the numbers; timed again in turns with the best method, all 7 were within 7% of it. The sweep times one method after the other, so on this noisy machine it needs such a second look.
- **Design:** still fits. Short texts have a proper way of their own now: no windows, everything exact at once.
- **Would teach most next:** other processors (AMD, slow gathers, ARM).
- **Plan:** (1) sweep on whatever processor comes next, (2) `buckets_look_up` with AVX2, (3) 100 letters with 25 errors, (4) starts of long queries with many errors.
