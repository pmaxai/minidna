# Progress
Updated: 2026-12-23 (run 1)

## Session
Focus: build done, now speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: finished

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201
Goals: S1, S2, S3, S4, S6 reached. S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- Scan method `bytes` for few patterns; open words in the index.
- Library `libminidna.a` with `src/minidna.h`; short genomes use `lanes`, too.
- FASTA with AVX2; index built in two steps; human-sized genome tested.
- Fuzzer `tools/fuzz.sh`; deep checks: 10 random seeds in both builds, 75,000 fuzz runs in two rounds of 10 minutes, one finding (fixed).
- Stages 7, 8, 9: alignments, shell, damaged files.
- Scan method `lanes` for many errors.
- Stages 5 and 6: seed index, IUPAC letters.
- Scan method `seeds`; cost model; candidates checked 16 at a time.
- Stage 4: packed genome in memory for FASTA and `.mdna`; search split into scan (windows) and verify (exact hits).

## Next (at most 10)
- Library: a fast way for many short texts (minidb rows); now 8 µs per text, about 1-2 µs looks possible.
- Index: notice damaged positions while using them (compare the word at the position), so that damage leads to a scan instead of lost hits.
- `guide-23-k3` with the index on 3.1 billion letters takes 90 ms per pattern: 5.6 million places. Smaller step or compressed positions?
- Large batches (200 guides, 100 million letters): the hash table no longer fits the first cache; try patterns in groups over cache-sized blocks, as `bytes` does.
- `verify.c` with SIMD for searches with very many hits.
- Test on a processor without AVX-512, and on ARM: never done.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-23, after 22 commits.
- **Helped most:** splitting the search into windows and exact verification. Every new method only had to be complete, not exact, and `unittests/test_search.c` compares them all on tiny pieces. Then seeds with errors in the parts: that alone reached S1-S4.
- **Wasted time:** measuring while the fuzzer or tests were running in the background (all numbers doubled); one speed-up written into a commit message without a measured "before" (corrected in EXPERIMENTS.md).
- **Failures that came back:** none. Edge cases of the cost model (many words, many parts) cost time, never hits.
- **Design:** fits all stages. The cost constants come from one processor; on others the choice may be a little off.
- **Would teach most next:** other hardware, and texts with many repeats.
- **Plan:** (1) short texts in the library, (2) damaged index positions, (3) batches in cache-sized blocks, (4) index for large genomes, (5) a slower processor.
