# Progress
Updated: 2026-12-23 (setup)

## Session
Focus: build | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: first agent run in progress; see "Current task"

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stages 5-9 not started
Benchmarks: see README.md

## Current task
Scan method `seeds`: cut the pattern into parts, list every short word that must appear in the genome near a hit
(also with 1-2 errors), look all words of all patterns up in one pass, verify what is left with `verify.c`.

## Done (latest 10, newest first)
- Stage 4: packed genome in memory for FASTA and `.mdna`; search split into scan (windows) and verify (exact hits).
- Setup: specification, tests with oracle, benchmark, first scan (Myers, one letter at a time).

## Next (at most 10)
- `seeds` scan; SIMD Myers for high error rates; index (stage 5); stages 6-9; docs.

## Parked (tried 3 times)

## Disputed tests

## Reflection (latest only; older ones in docs/history.md)
