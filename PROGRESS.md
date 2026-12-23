# Progress
Updated: 2026-12-23 (setup)

## Session
Focus: build | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: first agent run in progress; see "Current task"

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201
Goals: S1, S2, S3, S4, S6 reached. S5 reached on synth100m; impossible on ecoli (starting a process takes as long, see EXPERIMENTS.md).

## Current task
Reflection after the first 20 commits, then a fast library call for short texts.

## Done (latest 10, newest first)
- Scan method `bytes` for few patterns; open words in the index.
- Library `libminidna.a` with `src/minidna.h`; short genomes use `lanes`, too.
- FASTA with AVX2; index built in two steps; human-sized genome tested (search 1 ms per read, pack 31 s, 4 GB).
- Fuzzer `tools/fuzz.sh`, 45,000 runs without a finding after one fix.
- Stages 7, 8, 9: alignments, shell, damaged files.
- Scan method `lanes` for many errors.
- Stages 5 and 6: seed index, IUPAC letters.
- Scan method `seeds`; cost model; candidates checked 16 at a time.
- Stage 4: packed genome in memory for FASTA and `.mdna`; search split into scan (windows) and verify (exact hits).

## Next (at most 10)
- Library: a fast way for many short texts (minidb rows).
- Ideas in EXPERIMENTS.md: `check` from the known word on, index for FASTA in the shell.

## Parked (tried 3 times)

## Disputed tests

## Reflection (latest only; older ones in docs/history.md)
