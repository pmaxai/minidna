# minidna

minidna finds a short piece of DNA in a genome, also when some letters were changed, added or lost. It always finds every match. It is written in C17 without any libraries, and built by AI agents that work in iterations: they measure, reflect, and keep only what is right and faster.

The goal is to be the fastest exact search of its kind on an ordinary computer, and later the DNA search of [minidb](https://github.com/pmaxai/minidb).

## State (2026-12-23)

This is the starting point, before the first agent run: a simple scan that gives the right answers and is not fast yet.

| Stage | What | Public tests |
|---|---|---|
| 1 | scan, patterns up to 64 letters | 155/155 |
| 2 | FASTA as it comes, counting, errors | 123/123 |
| 3 | long patterns, many errors, many patterns | 105/105 |
| 4–9 | packed files, index, IUPAC letters, alignments, shell, damaged files | not started |

Milliseconds per pattern, one thread (2 cores, Intel Xeon @ 2.10GHz; `python3 tests/bench.py`). minidna is timed including the start and reading the FASTA file, the others for the search alone; Edlib only finds the best places, the other two all of them.

| Genome | Pattern | minidna | Edlib | Sassy |
|---|---|---|---|---|
| *E. coli*, 4.9 million letters | 23 letters, 3 errors | 32 | 38 | 4.5 |
| | 100 letters, 4 errors | 40 | 44 | 4.5 |
| | 1000 letters, 40 errors | 294 | 57 | 14 |
| synthetic, 100 million letters | 23 letters, 3 errors | 656 | 689 | 168 |
| | 100 letters, 4 errors | 959 | 610 | 211 |
| | 1000 letters, 40 errors | 4978 | 1352 | 322 |

## Quick start

```
$ ./build.sh
$ printf '>demo\nTTACGTACGTTTGACCA\n' > demo.fa
$ ./minidna search -k 1 -p ACGTACC -p TGGTC demo.fa
p1	demo	2	8	+	1
p1	demo	4	10	-	1
p2	demo	12	17	-	0
```

The columns: pattern, record, start, end, strand, number of errors. Positions count from 0, and the end is not included. `gcc` or `clang` is enough to build it.

## Files

- [SPEC.md](SPEC.md): what minidna must do, the stages and the speed goals.
- [AGENTS.md](AGENTS.md): how the agents work.
- [PROGRESS.md](PROGRESS.md), [EXPERIMENTS.md](EXPERIMENTS.md): where they are and what they tried.
- `tests/run.py` (tests), `tests/oracle.c` (the slow reference search that defines the answers), `tests/bench.py` (benchmarks), `tools/setup.sh` (gets the rivals and the *E. coli* genome).

minidna is a general search tool, not made for medical or legal decisions. Only public or synthetic genomes belong here.
