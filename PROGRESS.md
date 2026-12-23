# Progress
Updated: 2026-12-23 (run 4)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: finished (run 4)

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201
Goals: S1, S2, S3, S4, S6 reached. S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- An exact table of pairs of words for the seed scan: one load for two positions, 200 guides 95 -> 75 ms.
- Choosing the parts of long queries with many errors takes a third of the time.
- `lanes`: 32 at once for up to 16 letters; costs of places measured again, expected and real time now agree within about 25%.
- Several passes when there are very many words (1000 patterns with 4 errors: 6.1 -> 3.2 s).
- **Groups of parts have their own limits of errors** (`seeds.h`): 1000 letters with 200 errors 760 -> 106 ms, 100 letters with 10 errors and the index twice as fast.
- Starts of hits with more than 100 errors in one pass (32-bit numbers).
- Words listed twice as fast.
- A section of 64 letters next to the part instead of around it.
- `buckets.c`: words looked up without branches; `sections.c`: 8 to 16 letters next to the word first, 32 places at a time. 200 guides 126 -> 100 ms.
- `nibbles`: 30% faster by leaving out one `if`.

## Next (at most 10)
- Short texts with long patterns (10,000 letters, 1000 letters 40 errors): Edlib is a little faster. `scan_lanes_time` leaves out that a real hit makes all lanes compute all rows; `verify.c` then does the same again, one letter at a time.
- On a processor with slow gathers (`gather_data_sampling` says "Mitigation"): does the measurement in `word_filter_delay` lead to the right choices? `tools/sweep.py` with the portable build and avx2,avx512.
- 12 letters with 2 errors: `triples` expected 30% too fast (`tools/sweep.py`).
- `costs.c`: letter masks with mask registers, as in `rows.c` (EXPERIMENTS.md, "Ideas").
- `guide-23-k3` with the index on 3.1 billion letters: 37 ms per pattern, limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-23, run 4, after 9 commits. Deep checks clean: all tests in both builds, 10 random seeds in both, 9 minutes of fuzzing, 3.1 billion letters against `lanes`.
- **Helped most:** counting time per place instead of per search. 23 ns to look a word up and 19 to check it, where the instructions need a few: nearly all of it was wrong guesses of branches. And a wider comparison (`tools/compare.py`): it showed at once where a rival was faster, and led to the best idea of the run, limits for groups of parts.
- **Wasted time:** little. Comparing a native with a portable build again misled for a while, but showed that gcc's order of instructions for this Xeon is worse than its general one.
- **Failures that came back:** none. The first version of `sections.c` lost hits (unused rows must always match); comparing with the old program showed it in a minute.
- **Design:** simpler than before where it matters: one look-up for all scans, one limit per group instead of special rules for long queries.
- **Would teach most next:** other processors (slow gathers, AMD, ARM).
- **Plan:** (1) sweep on whatever processor comes next, (2) short texts with long patterns, (3) `costs.c`.
