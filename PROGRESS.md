# Progress
Updated: 2026-12-24 (run 8)

## Session
Focus: speed and ideas | since: 2026-12-23
Proposals: none waiting
Last run: finished (run 8)

## Status
stage1 155/155 | stage2 123/123 | stage3 105/105 | stage4 104/104 | stage5 104/104 | stage6 100/100 | stage7 100/100 | stage8 20/20 | stage9 201/201 | stage10 189/189
Goals: S1, S2, S3, S4, S6 reached; S7 reached for 4 errors (2.4 times) and 5 (3.5 times), with 3 it looks impossible (EXPERIMENTS.md, "Goal S7"). S5 reached on synth100m; on ecoli impossible for a new process per run (EXPERIMENTS.md, "Goal S5").
Library: `./build.sh lib`, `src/minidna.h`, done.
Benchmarks: README.md, perf/results.csv; `tools/compare.py` for a wider comparison with the rivals.

## Current task
None. Pick from "Next".

## Done (latest 10, newest first)
- Cost model for processors with slow gathers; `tools/words.sh` repaired (it read the wrong line of the trace). `auto` behind in 0 of 41 cases with AVX-512 and AVX2.
- `bounds` without exact letters, for batches with many errors: 64 patterns of 23 letters 6 errors in 100 million letters 2.8 -> 1.7 s.
- The faster comparison in `rows.c` for every AVX-512.
- **Scan method `bounds`** (`bounds.c`, `scan_bounds.c`): tables of the fewest errors, with prices for shifts, rule out 64 patterns at once at the exact letters. 61 guides with NGG in 3.1 billion letters, 4 errors 5.0 -> 2.8 s, 5 errors 16.0 -> 5.5.
- Words per pass checked with a third cache of 33 MB: the limits of run 7 are right there, too.
- One search with an index no longer estimates a scan first: 100 letters 4 errors in *E. coli* 35 -> 22 us, 1000 letters 40 errors 257 -> 160.
- Fewer passes over the genome with very many words: 61 guides with NGG, 5 errors in 3.1 billion letters 13 -> 9.9 s.
- Lists and tables of the seed scan on all threads; `seeds.c` split into `cuts.c` (cutting, cost model) and `seeds.c` (listing).
- Words before their part in the scan, too (`choose_skip_plain`): 200 patterns of 20 letters 2 errors in 3.1 billion letters 2.37 -> 1.82 s.
- Exact letters in `minidna_search_letters` without the slow way: 2.3 -> 0.23 us for 30 letters.

## Next (at most 10)
- `bounds` on a processor with VBMI (level 4): its numbers in `scan_bounds.c` are those of level 3 or guessed.
- `bounds` with the index: the places of exact letters are not in it, but the survivors of a first word could be; only an idea.
- In `bounds`, comparing one query costs about 20 ns, 11 of them in `rows_compare`. A hit ends right at the exact letters, so a comparison from there needs fewer letters.
- One pattern with many errors (23 letters 6 errors) is only 3 times as fast as Sassy, the least of all kinds of search: `lanes` does it.
- Many hits (61 guides, 6 errors): half of the time is `verify.c`, which looks at every window again for the exact letters (`anchor_near`, `starts.c`).
- 1000 patterns with 4 errors take 3 passes; if both strands of a pattern were cut the same way, one table of words that are the smaller of themselves and their reverse complement would halve that (only an idea, perhaps 10-15%).
- `guide-23-k3` with the index on 3.1 billion letters: limited by 4 KB pages (EXPERIMENTS.md, "Pages limit the index").
- Lists on all threads were only measured with 2 threads.
- ARM: never tested; `nibbles` could use `vqtbl1q_u8` there, `triples` `vqtbl4q_u8`.

## Parked (tried 3 times)

## Disputed tests
None. `tests/bench.py --human` needs more memory than this machine has (EXPERIMENTS.md, "Goal S6").

## Reflection (latest only; older ones in docs/history.md)
2026-12-24, run 8, after 8 commits. Deep checks clean: all tests in both builds, 13 random seeds in the fast and 10 in the checking build, 20 minutes of fuzzing (50,000 runs, 29,000 compared), 354 random searches compared with the program of run 7 (147 million hits), no data races.
- **Helped most:** asking when seeds stop saying anything (more words than there are different ones), and turning the question round for that case. A small simulation before any code told that the plain bound was too weak and that prices for shifts make it 20 times as sharp; it took minutes, and the first version of the method was right and 2.6 times as fast.
- **Also:** another processor again. It showed slow gathers for the first time, and that the cost model charged them in full.
- **Wasted time:** `bounds` with four words, built before its pass rate was measured with the real, coarser units; the simulation had finer ones. Two commands that ran into the time limit.
- **Failures that came back:** none in the hits that were released. `test_search.c` found the one wrong step (prices for queries that have ended) before it was committed, with patterns of 5 letters that nobody would measure.
- **Tools rot silently:** `tools/words.sh` had printed nonsense since a trace message was reworded. A tool that reads the trace has to match whole lines.
- **Design:** fits. `scan_bounds.c` has two ways to list places (exact letters, every n-th letter) and one way to look at them.
- **Would teach most next:** a real genome with `tools/human.py`; more than two threads; VBMI with `bounds`.
- **Plan:** (1) comparing from the exact letters, (2) verify for very many hits, (3) `bounds` on level 4, (4) one pass for both strands of a batch, (5) a sample of the genome's words for the cost model.
