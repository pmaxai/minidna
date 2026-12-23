# Old reflections

## Run 1
2026-12-23, after 22 commits.
- **Helped most:** splitting the search into windows and exact verification. Every new method only had to be complete, not exact, and `unittests/test_search.c` compares them all on tiny pieces. Then seeds with errors in the parts: that alone reached S1-S4.
- **Wasted time:** measuring while the fuzzer or tests were running in the background (all numbers doubled); one speed-up written into a commit message without a measured "before" (corrected in EXPERIMENTS.md).
- **Failures that came back:** none. Edge cases of the cost model (many words, many parts) cost time, never hits.
- **Design:** fits all stages. The cost constants come from one processor; on others the choice may be a little off.
- **Would teach most next:** other hardware, and texts with many repeats.
- **Plan:** (1) short texts in the library, (2) index for large genomes, (3) a slower processor.
