# Experiments

| Area | Method | Status | Key numbers | Branch or commit |
|---|---|---|---|---|
| scan | myers64 (one letter at a time, any length) | default | see README.md | first commit |

Status is one of: default, kept, dropped, returned, in progress.

## Ideas

Starting points, not a plan.

- **scan:** Myers' bit-parallel algorithm on 4 or 8 parts of the text at once with AVX2 / AVX-512 (Sassy, Beeloo & Groot Koerkamp 2025); both strands in one pass; many patterns at once, one per SIMD lane; only the rows that can still reach k (Ukkonen's band); a cheap filter that skips most of the text (q-gram counts, shift-and on a part of the pattern) and checks only what is left; comparing packed letters 32 or 64 at a time; Hamming distance first.
- **index:** a pattern with k errors, cut into k+1 pieces, has one piece without any error (pigeonhole), so look the pieces up and check around them; sorted positions of k-mers with direct addressing by the first 12 letters; only every n-th position (then pieces must be longer); minimizers; suffix array or FM-index with search schemes for errors inside the pieces; pieces chosen by how rare they are; a bit table that only says "not here".
- **packing:** 2 bits per letter with a list of N ranges; two bit planes, which may suit bit-parallel comparing better.
- **unusual:** generating machine code for one pattern; an automaton for all patterns together; letting the index answer how many candidates a pattern has and choosing index or scan from that.

## Details
