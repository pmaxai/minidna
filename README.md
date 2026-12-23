# minidna

minidna finds a short piece of DNA in a genome, also when some letters were changed, added or lost. It always finds every match. It is written in C17 without any libraries, and built by AI agents that work in iterations: they measure, reflect, and keep only what is right and faster.

The goal is to be the fastest exact search of its kind on an ordinary computer, and later the DNA search of [minidb](https://github.com/pmaxai/minidb).

## State (2026-12-23)

All nine stages of [SPEC.md](SPEC.md) pass their public tests (1012 of 1012): scan, packed files, seed index, IUPAC letters, alignments, shell, damaged files. In every benchmark that Sassy also runs, minidna gives exactly the same hits.

Milliseconds per pattern, one thread, forward strand, all hits (2 cores, Intel Xeon @ 2.10GHz with AVX-512; `python3 tests/bench.py`). minidna is timed from start to exit, the others for the search alone; Edlib only finds the best places, the other two all of them.

| Genome | Pattern | minidna, FASTA | packed | index | Edlib | Sassy |
|---|---|---|---|---|---|---|
| *E. coli*, 4.9 million letters | 23 letters, 3 errors | 1.4 | 0.73 | 0.43 | 59 | 5.0 |
| | 100 letters, 4 errors | 0.88 | 0.33 | 0.26 | 32 | 3.5 |
| | 1000 letters, 40 errors | 2.2 | 1.3 | 1.1 | 50 | 13 |
| | 200 patterns of 23 letters, 3 errors | 0.13 | 0.11 | 0.15 | | 3.8 |
| synthetic, 100 million letters | 23 letters, 3 errors | 11 | 4.1 | 2.3 | 919 | 190 |
| | 100 letters, 4 errors | 7.2 | 1.1 | 0.21 | 897 | 336 |
| | 1000 letters, 40 errors | 22 | 3.6 | 1.3 | 1148 | 270 |
| | 200 patterns of 23 letters, 3 errors | 1.9 | 1.3 | 1.3 | | |

The rows without a number of patterns use 10 patterns (4 for 1000 letters), and minidna answers them all in one pass while the others take one after the other. With a single pattern in the packed 100 million letters, minidna needs 13 ms for 23 letters and 7 ms for 100 letters (3.8 and 0.6 ms with the index), Sassy 159 and 212 ms (best of several runs).

A synthetic genome as large as the human one (3.1 billion letters) works on a computer with 8 GB of memory. Packing it with the index takes 25 seconds and 4 GB of memory; the file has 0.78 GB for the letters and 3.4 GB for the index. Finding 10 patterns of 100 letters with up to 4 errors takes 20 ms once the file is in the system's cache, and 10 patterns of 23 letters with 3 errors 0.9 seconds (1.4 seconds without the index).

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

For C programs there is a library: `./build.sh lib` makes `libminidna.a`, and [src/minidna.h](src/minidna.h) describes its few functions.

The columns: pattern, record, start, end, strand, number of errors. Positions count from 0, and the end is not included. `gcc` or `clang` is enough to build it.

## Files

- [SPEC.md](SPEC.md): what minidna must do, the stages and the speed goals.
- [AGENTS.md](AGENTS.md): how the agents work.
- [docs/USAGE.md](docs/USAGE.md): every command with examples. [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md): how it works. [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md): building, testing, measuring.
- [PROGRESS.md](PROGRESS.md), [EXPERIMENTS.md](EXPERIMENTS.md): where they are and what they tried.
- `tests/run.py` (tests), `tests/oracle.c` (the slow reference search that defines the answers), `tests/bench.py` (benchmarks), `tools/setup.sh` (gets the rivals and the *E. coli* genome).

minidna is a general search tool, not made for medical or legal decisions. Only public or synthetic genomes belong here.
