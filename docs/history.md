# Old reflections

## Run 1
2026-12-23, after 22 commits.
- **Helped most:** splitting the search into windows and exact verification. Every new method only had to be complete, not exact, and `unittests/test_search.c` compares them all on tiny pieces. Then seeds with errors in the parts: that alone reached S1-S4.
- **Wasted time:** measuring while the fuzzer or tests were running in the background (all numbers doubled); one speed-up written into a commit message without a measured "before" (corrected in EXPERIMENTS.md).
- **Failures that came back:** none. Edge cases of the cost model (many words, many parts) cost time, never hits.
- **Design:** fits all stages. The cost constants come from one processor; on others the choice may be a little off.
- **Would teach most next:** other hardware, and texts with many repeats.
- **Plan:** (1) short texts in the library, (2) index for large genomes, (3) a slower processor.

## Run 2
2026-12-23, after 17 commits.
- **Helped most:** another processor. Without VBMI single patterns were twice as slow, and the answer (`nibbles`) turned out faster than the VBMI method of run 1. Then measuring many kinds of pattern instead of the four of the benchmark: 100 letters with 10 errors was up to 8 times too slow with an index, unseen until then.
- **Wasted time:** three ideas against waiting for memory (ring of places, single loads for the table, loading all pages at once) that changed nothing; a small program for each idea first would have told so in minutes. One comparison of a native with a portable build.
- **Failures that came back:** none, but the space bug lived since the first version: all tests and the fuzzer ran with one kind of instructions and only looked for crashes. Now they compare.
- **Design:** still fits. Methods and cost model grow; `tools/sweep.py` keeps them honest. Its numbers come from one Xeon again.
- **Would teach most next:** a VBMI machine, then real genomes with their repeats.
- **Plan:** (1) `nibbles` and `bytes` side by side, (2) prepared patterns in the library, (3) starts with SIMD, (4) a larger real genome if one ever becomes available.

## Run 3
2026-12-23, after 11 commits.
- **Helped most:** one question, "why does the filter take twice as long as in memory?". The answer (fetching ahead) was one line and helped every scan. Then small test programs before building anything: `triples` was measured an hour before it was finished.
- **Wasted time:** little. Twice noise looked like a regression; the machine has two speeds (25 or 34 ms for the same work). Only alternating runs and the best of several say anything.
- **Failures that came back:** cost models. Each speed-up shifts the balance between the methods, so `tools/sweep.py` has to follow each one, also for AVX2 and AVX-512 (portable build). The bug with the words chosen twice was found only by a genome of 3.1 billion letters: `sweep.py` took the best of 5 runs and hid it (now it also reports runs that take far longer than usual).
- **Design:** fits. A decision must be made once and handed on, never made again elsewhere.
- **Would teach most next:** a processor with slow gathers, and an AMD one.
- **Plan:** (1) sweep on whatever processor comes next, (2) masks in `costs.c`, (3) look-ups for many guides.

## Run 4
2026-12-23, after 9 commits. Deep checks clean: all tests in both builds, 10 random seeds in both, 9 minutes of fuzzing, 3.1 billion letters against `lanes`.
- **Helped most:** counting time per place instead of per search. 23 ns to look a word up and 19 to check it, where the instructions need a few: nearly all of it was wrong guesses of branches. And a wider comparison (`tools/compare.py`): it showed at once where a rival was faster, and led to the best idea of the run, limits for groups of parts.
- **Wasted time:** little. Comparing a native with a portable build again misled for a while, but showed that gcc's order of instructions for this Xeon is worse than its general one.
- **Failures that came back:** none. The first version of `sections.c` lost hits (unused rows must always match); comparing with the old program showed it in a minute.
- **Design:** simpler than before where it matters: one look-up for all scans, one limit per group instead of special rules for long queries.
- **Would teach most next:** other processors (slow gathers, AMD, ARM).
- **Plan:** (1) sweep on whatever processor comes next, (2) short texts with long patterns, (3) `costs.c`.

2026-12-23, run 5, after 5 commits. Deep checks clean: all tests in both builds, 10 random seeds in both, 10 minutes of fuzzing (30,000 runs, 17,700 compared), and 6 kinds of pattern with many errors in 100 million letters against the program of run 4 with three kinds of instructions.
- **Helped most:** asking what limits a loop: how many steps there are, or that each waits for the one before. A small test program for one loop showed the possible gain before anything was rewritten. And reading the assembly: gcc's slow code for long vectors had been there since run 1, on the most common processors.
- **Wasted time:** little. The first try with short vectors in `rows_template.h` gave nothing and was dropped too early: gprof showed later that half of the time was spent there, and the vectors only had to take their steps in turns. Measure the share of a loop first, then decide.
- **Failures that came back:** cost models again. A faster `lanes` moved two choices to the wrong side; a hit that only one method was charged for made another one worse. `tools/sweep.py`: 0 of 82 cases behind, and 7 in a second run after a last change of the numbers; timed again in turns with the best method, all 7 were within 7% of it. The sweep times one method after the other, so on this noisy machine it needs such a second look.
- **Design:** still fits. Short texts have a proper way of their own now: no windows, everything exact at once.
- **Would teach most next:** other processors (AMD, slow gathers, ARM).
- **Plan:** (1) sweep on whatever processor comes next, (2) `buckets_look_up` with AVX2, (3) 100 letters with 25 errors, (4) starts of long queries with many errors.

## Run 6
2026-12-23, after 11 commits. Deep checks clean: all tests in both builds, 20 random seeds in both, 16 minutes of fuzzing (59,000 runs, 35,000 compared), about 9,000 comparisons with the program of run 5 on 90 million hits, no data races.
- **Helped most:** looking at the trace of a large search instead of the usual benchmarks: a whole second pass for 313 words had been there since run 4. And asking what is already known but not used: a word tells how many errors its part has, an exact letter where a hit can be. Both gave more than any faster loop.
- **Wasted time:** two versions of the rank lookup with gathers (slower: 8 loads wait for the slowest one, and nothing is fetched ahead), and smaller seeds for speed (they only save memory). Each time the caches were blamed before the loops had been measured. A sweep over 90 shapes with 5 errors ran into the time limit.
- **Failures that came back:** cost models. A cheaper step makes old estimates wrong elsewhere (the quick estimate for many parts, the index in genomes larger than the caches). Comparing expected and real time for 16 kinds of search after each change found all of them.
- **Design:** `seeds.c` (473 lines) and `scan_seeds.c` (327) hold most of the ideas; the next larger one should first move the cutting out of `seeds.c`.
- `main` got commits from another session during this run (tools/human.py; stage 10 in SPEC.md and tests/). Fetch before every push, and read SPEC.md again when it changed.
- **Would teach most next:** `tools/human.py` on a real genome (not from here: it downloads), and a processor without AVX-512.
- **Plan:** (1) exact letters in the index and in short texts, (2) 5 errors with the rule, (3) one pass for both strands of a batch, (4) starts of long queries with many errors.

## Run 7
2026-12-24, after 11 commits. Deep checks clean: all tests in both builds, 13 random seeds in the fast and 10 in the checking build, 20 minutes of fuzzing (60,000 runs, 35,000 compared), 1100 random searches compared with the program of run 6 (218 million hits), no data races.
- **Helped most:** asking why the index did not gain from exact letters. The answer had nothing to do with exact letters: of the four offsets a word can have, one lost three letters of its part, and nearly all places came from it. Letting words begin before their part made most index searches 2 to 5 times as fast, and helped the scan, too.
- **Then:** counting instead of guessing. 400,000 compared places of which 200,000 were known already; 1100 word counts per choice, nearly all of them the same; 4 passes over the genome where one does.
- **Wasted time:** a comparison against a file that did not exist (every program gave the same error, "0 differences"): a check has to look at exit codes and at the number of hits. Measuring while the machine was disturbed: look at Edlib's and Sassy's times first.
- **Failures that came back:** speed-ups for large genomes that made choosing slower for short texts (`tools/compare.py` showed it). Measure single searches in `shell`, too, after every change to the cost model.
- **Design:** the public tests hardly ever reach the index, because their genomes are small. `MINIDNA_INDEX=always` closes that; it found a word without letters at once. `scan_seeds.c` and `cuts.c` (330 lines each) are fine.
- **Would teach most next:** a real genome with `tools/human.py`, more than two threads, a processor with a small third cache (this one has 260 MB; the 6 million words per pass were only measured here).
- **Plan:** (1) words per pass on a smaller cache, (2) one pass for both strands of a batch, (3) places by chance in genomes with repeats (a sample of the genome's words), (4) next letters of a word in the free bits of the index, for long parts, (5) 5 errors with the rule.

## Run 8
2026-12-24, run 8, after 8 commits. Deep checks clean: all tests in both builds, 13 random seeds in the fast and 10 in the checking build, 20 minutes of fuzzing (50,000 runs, 29,000 compared), 354 random searches compared with the program of run 7 (147 million hits), no data races.
- **Helped most:** asking when seeds stop saying anything (more words than there are different ones), and turning the question round for that case. A small simulation before any code told that the plain bound was too weak and that prices for shifts make it 20 times as sharp; it took minutes, and the first version of the method was right and 2.6 times as fast.
- **Also:** another processor again. It showed slow gathers for the first time, and that the cost model charged them in full.
- **Wasted time:** `bounds` with four words, built before its pass rate was measured with the real, coarser units; the simulation had finer ones. Two commands that ran into the time limit.
- **Failures that came back:** none in the hits that were released. `test_search.c` found the one wrong step (prices for queries that have ended) before it was committed, with patterns of 5 letters that nobody would measure.
- **Tools rot silently:** `tools/words.sh` had printed nonsense since a trace message was reworded. A tool that reads the trace has to match whole lines.
- **Design:** fits. `scan_bounds.c` has two ways to list places (exact letters, every n-th letter) and one way to look at them.
- **Would teach most next:** a real genome with `tools/human.py`; more than two threads; VBMI with `bounds`.
- **Plan:** (1) comparing from the exact letters, (2) verify for very many hits, (3) `bounds` on level 4, (4) one pass for both strands of a batch, (5) a sample of the genome's words for the cost model.

## Run 9
2026-12-24, run 9, after 2 merged branches. Deep checks clean: all tests in both builds, 10 random seeds in each build, clang, 9 minutes of fuzzing (26,000 runs, 15,000 compared), no data races, the same hits as the program of run 8 in every comparison, also in 3.1 billion letters.
- **Helped most:** counting before optimising. The plan was to compare faster; the count showed that 98 of 100 comparisons in `bounds` were for nothing, so a second cheap question saved more than a faster comparison could. The simulation (about 20 minutes with all prices) also found that one price of run 8 was wrong for many errors.
- **Also:** the trace. `windows found` was a `qsort` of 3.6 million entries that took longer than verifying; nobody had looked, because it is small with few hits.
- **Wasted time:** processes writing into one file at the same time (lines mixed up, the search for prices had to run again); three "regressions" that were noise. Repeat before looking for a cause.
- **Failures that came back:** none, no wrong hit in any step.
- **Design:** fits. `verify.c` (400 lines) now has three ways for small windows: `cells.c`, `costs.c` for longer queries, one by one. A band in `cells.c` could replace the second.
- **Would teach most next:** a real genome with `tools/human.py`; more than two threads; an AMD processor.
- **Plan:** (1) `cells.c` with a band for reads, (2) a band of 16 diagonals for comparing in `bounds`, (3) one pattern with many errors, (4) one pass for both strands of a batch, (5) a sample of the genome's words for the cost model.

## Run 10
2026-12-24, run 10, after 9 commits and 2 merged branches. Deep checks clean: all tests in both builds, 10 or more random seeds in each build, clang, 19 minutes of fuzzing (46,000 runs, 27,000 compared), no wrong hit in what was merged; `tools/compare.py` faster in all 30 searches, `tools/sweep.py` `auto` behind in 1 of 61 cases by 22%.
- **Helped most:** counting steps per cell before writing code. Myers' algorithm on 32 lanes does 26 cells per step, one bit per lane 70; a prototype of 40 lines confirmed it in ten minutes. The oldest way (compute everything) is now faster than seeds for many errors.
- **Also:** asking what is in a number. "Verified" contained 18 ms of printing; the time of `planes` for one pattern was half loading from memory.
- **Wasted time:** three commands that ran into the time limit (the unit tests take 3.5 minutes now, all tests in both builds 5).
- **Failures:** one, before the merge: leaving out rows of `planes` looked only at the new last row and lost hits (300 letters, 60 errors). Comparing the hits of every method after each measurement found it at once; the random tests then got the method, too. A clone can be shallow (`git fetch --unshallow`): then main looks rewritten.
- **Regression found late:** one search in 10,000 letters got 1 us slower by choosing twice. `tools/compare.py` again showed it; run it after every change to the cost model.
- **Design:** fits. `lanes` is only left for queries above 2048 letters and very short genomes; if `planes` learned those, 450 lines could go.
- A remote branch `tmp-sort` was pushed by mistake; it is merged and means nothing.
- **Would teach most next:** a real genome with `tools/human.py`; more than two threads; an AMD processor.
- **Plan:** (1) `planes` instead of `lanes` everywhere, (2) one pass for both strands of a batch, (3) a sample of the genome's words for the cost model, (4) next letters in the free bits of the index, (5) faster unit tests.

## Run 11
2026-12-24, run 11, after 9 commits. Deep checks: all tests in both builds, 10 random seeds in each build, clang, data race build. Fuzzing found one mistake of this run (below); after the fix 19 minutes (43,000 runs, 25,000 compared) without one.
- **Helped most:** asking what does *not* get faster. Two threads gave nothing for whole kinds of search: one task for all queries, new threads waiting on the wrong processor, hits handed on by one thread. All three were cheap to fix. And measuring the choice itself: it took longer than the search it was for.
- **A lower bound beats a faster estimate:** most cuts that were calculated could never win, and one line of arithmetic shows it. Comparing old and new choices in 150,000 random cases made sure that nothing else changed.
- **Wasted time:** an hour on searches that sometimes took 18 instead of 7 us. It was the processor (EXPERIMENTS.md, "Wide vectors after a pause"); one test with pauses would have shown it at once. Twice I fooled myself with wrong instruments.
- **Failure:** `planes` divided by zero in an empty genome, pushed for an hour, only with `MINIDNA_SCAN=planes`. The fuzzer found it within minutes, so: a minute of fuzzing before every push that changes the search. `test_search.c` now has empty genomes.
- **Design:** `lanes` must stay (up to 4 times faster for long queries in short genomes); the plan to remove it is dropped.
- **Would teach most next:** a machine with more than two threads, a real genome with `tools/human.py`, an AMD processor.
- **Plan:** (1) one pass for both strands of a batch, (2) next letters in the free bits of the index, (3) sharing the first rows of `planes` only if large batches with many errors matter, (4) printing on another thread (half of the serial part with millions of hits).

## Run 12
2026-12-24, run 12, after 4 commits. Deep checks clean: all tests in both builds, 8 random seeds (3 in the checking build), clang (gcc-12 is not installed here), 18 minutes of fuzzing in five parts (44,000 runs, 26,000 compared).
- **Helped most:** kinds of search that no benchmark has: long reads with 8-15% errors, and only the best hits instead of `--all`. Two old rules were wrong for them, each measured only with short patterns.
- **Expected against real time:** the trace prints both. Where they differed most (99 and 335 ms) the model was not wrong, the code did needless work. Look there first.
- **Tests that cannot fail:** three wrong versions of `text.c`, made on purpose, showed that the random test of the library noticed none of the subtle mistakes. Now it has matches with exactly k errors, spread evenly or all on one side. One mutant (the end of the window without the k letters more) is still only found by a longer run with such cases.
- **Wasted time:** little; single timings on this machine vary by up to 50%, so only medians of alternating runs count.
- **Failures:** none, no wrong hit in any step.
- **Would teach most next:** a machine with more than two threads, a real genome with `tools/human.py`, an AMD processor.
- **Plan:** (1) reads with 8-15% errors in `tools/sweep.py`, (2) the table for millions of words, also on several threads, (3) one pass for both strands of a batch, (4) next letters in the free bits of the index.

## Run 13
2026-12-25, run 13, after 4 commits. Deep checks clean: all tests in both builds, 9 random seeds, clang (gcc-12 is not installed here), all unit tests, data race build, 13 minutes of fuzzing (25,000 runs, 14,000 compared), 28 minutes of `tools/same.py` (16,000 searches, 14 million hits).
- **Helped most:** the trace of a kind of search that no benchmark has, step by step. Reading patterns and listing words took 17 of 50 ms and nobody had looked, because both were small for guides.
- **Hidden costs found:** a division in the condition of a loop over all seeds (the compiler can't take it out when something is written to memory), a counter read back from memory for each place, a loop over letters where the masks are already there.
- **Wasted time:** guessing where memory is slow. Neither reusing it nor better places for the lists gave much; the division above was half of a step and only timing inside of the step showed it.
- **Failures:** none, no wrong hit in any step.
- **Would teach most next:** a machine with more than two threads, a real genome with `tools/human.py`, an AMD processor.
- **Plan:** (1) one pass for both strands of a batch, (2) next letters in the free bits of the index, (3) the numbers of places in genomes with repeats.
