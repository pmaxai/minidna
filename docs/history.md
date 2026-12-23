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
