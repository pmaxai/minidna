# minidna

minidna finds a short piece of DNA in a genome, also when some letters were changed, added or lost. It always finds every match. It is written in C17 without any libraries, and built by AI agents that work in iterations: they measure, reflect, and keep only what is right and faster.

The goal is to be the fastest exact search of its kind on an ordinary computer, and later the DNA search of [minidb](https://github.com/pmaxai/minidb).

## State (2026-12-25)

All ten stages of [SPEC.md](SPEC.md) pass their public tests (1201 of 1201): scan, packed files, seed index, IUPAC letters, alignments, shell, damaged files, exact letters such as the NGG of CRISPR guides. In every benchmark that Sassy also runs, minidna gives exactly the same hits.

Milliseconds per pattern, one thread, forward strand, all hits (2 cores, Intel Xeon @ 2.10GHz with AVX-512 and its byte permutations (VBMI); `python3 tests/bench.py`). minidna is timed from start to exit, the others for the search alone; Edlib only finds the best places, the other two all of them.

| Genome | Pattern | minidna, FASTA | packed | index | Edlib | Sassy |
|---|---|---|---|---|---|---|
| *E. coli*, 4.9 million letters | 23 letters, 3 errors | 0.47 | 0.28 | 0.35 | 27.1 | 2.95 |
| | 100 letters, 4 errors | 0.36 | 0.18 | 0.17 | 30.1 | 3.42 |
| | 1000 letters, 40 errors | 0.96 | 0.54 | 0.47 | 42.0 | 12.3 |
| | 200 patterns of 23 letters, 3 errors | 0.07 | 0.04 | 0.04 | | 3.23 |
| synthetic, 100 million letters | 23 letters, 3 errors | 9.35 | 3.57 | 0.93 | 787 | 192 |
| | 100 letters, 4 errors | 3.98 | 0.55 | 0.22 | 682 | 260 |
| | 1000 letters, 40 errors | 8.56 | 1.68 | 0.64 | 1353 | 224 |
| | 200 patterns of 23 letters, 3 errors | 0.39 | 0.36 | 0.27 | | |

The rows without a number of patterns use 10 patterns (4 for 1000 letters), and minidna answers them all in one pass while the others take one after the other. Without VBMI a single pattern takes up to twice as long, with only AVX2 longer still.

A synthetic genome as large as the human one (3.1 billion letters) works on a computer with 8 GB of memory. Packing it with the index takes 20 seconds and 4 GB of memory; the file has 0.78 GB for the letters and 3.4 GB for the index. Once the file is in the system's cache, finding 10 patterns of 100 letters with up to 4 errors takes about 0.02 seconds, and 10 patterns of 23 letters with 3 errors 0.15 seconds (1 second without the index).

Guides with their NGG (`--iupac --exact-end 3`), 61 at once on both strands in 3.1 billion synthetic letters, one thread, on a Xeon @ 2.10GHz: 1.3 seconds with 3 errors, 1.8 with 4, 3.0 with 5, 10 with 6 (17 million hits); with an index, on a Xeon @ 2.80GHz without VBMI, 0.22 seconds with 2 errors and 0.9 with 3. Patterns of which 8 or more letters must match exactly are found in the time that these letters take, however many errors the rest may have.

Long reads with many errors, 300 at once in *E. coli*, both strands, one thread: 1000 letters with up to 80 errors 0.035 seconds, with 120 errors 0.15, with 150 errors 0.17 (0.12 with two threads).

Several threads (`--threads`) help from searches of about 0.3 ms on. Many errors are fast, too: in 100 million letters, both strands, one pattern of 1000 letters with up to 200 errors takes 0.08 seconds, with 270 errors 0.3, one of 100 letters with 25 errors 0.045, one of 23 letters with 6 errors 0.022. `python3 tools/compare.py` compares minidna with Sassy, Edlib and Python on your own computer, for ten kinds of search in three genomes, with every tool holding the genome in memory. On the Xeon @ 2.60GHz minidna without an index is the fastest in all 30 when nothing disturbs it, up to 158 times (100 guides at once in 100 million letters, against Sassy). In the smallest genome (10,000 letters) a search takes only 5 to 20 microseconds, and there the order of the first few rows changes from run to run. On a Xeon @ 2.10GHz it was the fastest in 29: Edlib, which only finds the best places, took 0.22 milliseconds for 1000 letters with 200 errors there, minidna 0.31 for all of them. One search with an index takes about 0.01 milliseconds for 100 letters with 4 errors in *E. coli* or in 100 million synthetic letters, with the genome already in memory, and 0.06 milliseconds for 1000 letters with 40 errors in the latter.

## Quick start

```
$ ./build.sh
$ printf '>demo\nTTACGTACGTTTGACCA\n' > demo.fa
$ ./minidna search -k 1 -p ACGTACC -p TGGTC demo.fa
p1	demo	2	8	+	1
p1	demo	4	10	-	1
p2	demo	12	17	-	0
```

Packed files open at once and are searched faster, most of all with an index:

```
$ ./minidna pack --index genome.fa -o genome.mdna
$ ./minidna search -k 3 -p ACGTTGCATTGCAGGATCCATGG genome.mdna
$ ./minidna shell genome.mdna
```

For C programs there is a library: `./build.sh lib` makes `libminidna.a`, and [src/minidna.h](src/minidna.h) describes its few functions. It also searches many short texts at once, such as a column of a database: 100,000 texts of 200 letters take about 10 ms. Where they come one at a time, a prepared pattern takes about 0.4 µs for each that has no hit.

The columns: pattern, record, start, end, strand, number of errors. Positions count from 0, and the end is not included. `gcc` or `clang` is enough to build it.

## Files

- [SPEC.md](SPEC.md): what minidna must do, the stages and the speed goals.
- [AGENTS.md](AGENTS.md): how the agents work.
- [docs/USAGE.md](docs/USAGE.md): every command with examples. [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md): how it works. [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md): building, testing, measuring.
- [PROGRESS.md](PROGRESS.md), [EXPERIMENTS.md](EXPERIMENTS.md): where they are and what they tried.
- `tests/run.py` (tests), `tests/oracle.c` (the slow reference search that defines the answers), `tests/bench.py` (benchmarks), `tools/setup.sh` (gets the rivals and the *E. coli* genome).

minidna is a general search tool, not made for medical or legal decisions. Only public or synthetic genomes belong here.
