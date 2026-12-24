# Progress
Updated: 2026-12-24 (run 12)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: unfinished: run 12 goes on with the first point of "Next"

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

## Next (at most 10)
- Reads of 1000 to 5000 letters with 8-15% errors, many at once: with 1 to 3 million words, listing them and building the table take 100 of 150 ms (60 reads of 5000 letters in *E. coli*). No tool of ours measures such reads yet; `tools/sweep.py` should.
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
2026-12-24, run 12, after 3 commits. Deep checks clean: all tests in both builds, 8 random seeds (3 in the checking build), clang (gcc-12 is not installed here), 16 minutes of fuzzing in four parts (39,000 runs, 23,000 compared).
- **Helped most:** kinds of search that no benchmark has: long reads with 8-15% errors, and only the best hits instead of `--all`. Two old rules were wrong for them, each measured only with short patterns.
- **Expected against real time:** the trace prints both. Where they differed most (99 and 335 ms) the model was not wrong, the code did needless work. Look there first.
- **Tests that cannot fail:** three wrong versions of `text.c`, made on purpose, showed that the random test of the library noticed none of the subtle mistakes. Now it has matches with exactly k errors, spread evenly or all on one side. One mutant (the end of the window without the k letters more) is still only found by a longer run with such cases.
- **Wasted time:** little; single timings on this machine vary by up to 50%, so only medians of alternating runs count.
- **Failures:** none, no wrong hit in any step.
- **Would teach most next:** a machine with more than two threads, a real genome with `tools/human.py`, an AMD processor.
- **Plan:** (1) reads with 8-15% errors in `tools/sweep.py`, (2) listing words and building the table for millions of words (100 of 150 ms for 60 reads of 5000 letters), (3) one pass for both strands of a batch, (4) next letters in the free bits of the index.
