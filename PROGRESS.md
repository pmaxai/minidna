# Progress
Updated: 2026-12-23 (run 3)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: finished (run 3)

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201
Goals: S1, S2, S3, S4, S6 reached. S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- Checker: exact parts with one load, query masks 8 letters at a time (1000 reads, genome with repeats: 176 -> 139 ms).
- Index and scan weighed by the same measure where the genome has repeats.
- **Bug fixed** (speed only): the seed scan chose its words twice and could end with none, 10 times slower. Now once.
- `lanes`: 20-30% faster; the cost model measures how fast the processor gathers.
- `rows.c`: comparing places with fewer steps on level 4 (15.9 -> 9.5 ns).
- FASTA: 64 characters at once, 39 -> 22 ms per 100 million letters.
- Choosing a method costs 0.02 instead of 0.2 ms for guides.
- `triples` (merged from exp/scan-triples): single patterns twice as fast with AVX-512 VBMI; `bytes` dropped.
- All scans fetch 2 KB ahead: the processor's own fetching stops at every page.
- Library: `minidna_prepare` and `minidna_search_letters` for texts that come one at a time (2.7 -> 0.44 us).

## Next (at most 10)
- On a processor with slow gathers (`gather_data_sampling` says "Mitigation"): does the measurement in `word_filter_delay` lead to the right choices? `tools/sweep.py` with the portable build and avx2,avx512.
- `costs.c`: letter masks with mask registers, as in `rows.c` (EXPERIMENTS.md, "Ideas").
- Many guides: with 200, a third of the time is looking up which words stand at a place (22 ns each).
- `guide-23-k3` with the index on 3.1 billion letters: 40 ms per pattern, limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-23, run 3, after 11 commits.
- **Helped most:** one question, "why does the filter take twice as long as in memory?". The answer (fetching ahead) was one line and helped every scan. Then small test programs before building anything: `triples` was measured an hour before it was finished.
- **Wasted time:** little. Twice noise looked like a regression; the machine has two speeds (25 or 34 ms for the same work). Only alternating runs and the best of several say anything.
- **Failures that came back:** cost models. Each speed-up shifts the balance between the methods, so `tools/sweep.py` has to follow each one, also for AVX2 and AVX-512 (portable build). The bug with the words chosen twice was found only by a genome of 3.1 billion letters: `sweep.py` took the best of 5 runs and hid it (now it also reports runs that take far longer than usual).
- **Design:** fits. A decision must be made once and handed on, never made again elsewhere.
- **Would teach most next:** a processor with slow gathers, and an AMD one.
- **Plan:** (1) sweep on whatever processor comes next, (2) masks in `costs.c`, (3) look-ups for many guides.
