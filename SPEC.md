# minidna: specification

minidna finds a short piece of DNA in a genome, also when some letters were changed, added or lost. It always finds **every** match, never "most of them", and should be the fastest program that does so on an ordinary computer. Later it becomes the DNA search of [minidb](https://github.com/pmaxai/minidb).

This file, `AGENTS.md`, `tests/` and `ops/` are fixed: the agents never change them. If a test seems wrong, see "Disputed tests" in `AGENTS.md`.

## Main goals, in this order

1. **Right.** Exactly the hits defined below. A fast wrong answer is worth nothing.
2. **Fast.** First beat Edlib, then Sassy (`tests/bench.py` measures both), then the scan itself by means of an index.
3. **Small.** Little memory and small files: a human genome (3.1 billion letters) has to work on a normal computer with 8 GB.
4. **Easy to use and to pick up.** Clear errors, clear code, current documentation.

## Hard rules

1. C17, with libc, POSIX and threads only. No other libraries, no copied code from Edlib, Sassy or others. Ideas from published papers are welcome; name the paper in `EXPERIMENTS.md`.
2. The tests and `tests/oracle.c` define the answers. `src/` never uses the oracle, and rivals are only used for comparison.
3. No special cases for tests or benchmarks: nothing that recognises their data, patterns, sizes or file names. Tests are also run with `--seed random`.
4. Never crash, hang or read outside memory, whatever the input. Errors go to stderr as one line `error: …` that says what to do, with exit code 2 and nothing on stdout.
5. Everything has to work without AVX2 or AVX-512 too. Faster code for newer processors is chosen when the program runs or by the build, and gives identical answers.
6. Only public or synthetic genomes. Never add DNA of a person who could be identified, and never commit genome files.
7. minidna is a general search tool. It does not design sequences, and nobody should make medical or legal decisions from its output.

## What a hit is

A **pattern** P of length m is searched in every **record** (sequence) of the genome with at most k errors, 0 ≤ k < m. An error is one changed, one missing or one extra letter (edit distance).

- Letters: A, C, G, T; lower case is the same, U is T. Any other letter in the genome (N, R, …) matches nothing. A match never crosses from one record into the next.
- Positions count from 0; `start` is included, `end` is not.
- For every end position e, cost(e) is the smallest edit distance between P and any piece of the record that ends at e. e is a **hit** when cost(e) ≤ k.
- `start` is the largest s for which the piece [s, e) has the distance cost(e).
- **Both strands:** the minus strand is searched by looking for the reverse complement of P in the record as written, so its positions also count along the record.
- **`--all`** reports every hit. **Without it** (the default), each unbroken run of neighbouring hit ends, per record and strand, is reported once: the end with the smallest cost, and the first of those.
- **Exact letters:** `--exact-start S` and `--exact-end E` say that the first S and the last E letters of every pattern allow no error: each has to match its own letter of the genome, one beside the other. Only the free letters between them may have errors, and k must be smaller than their number. cost(e) then only looks at pieces that begin and end with matching exact letters. The rule belongs to the pattern, so on the minus strand it applies to the reverse complement, the other way round. Everything else (`start`, `--all`, runs, order) stays as it is. For a CRISPR guide with its NGG this is `--iupac --exact-end 3`, for Cas12a with TTTV in front `--iupac --exact-start 4`.
- Order: by pattern (as given), record (as in the file), end, then `+` before `-`.

`tests/oracle.c` computes exactly this. It was compared with Edlib and Sassy, and for exact letters with `sassy crispr` and a brute-force search.

## Command line

```
minidna search [-k N] [--all] [--forward-only] [--count] [--threads N] [--iupac] [--align]
               [--exact-start N] [--exact-end N]
               (-p LETTERS | -f PATTERNS.fa)...  GENOME
minidna pack [--index] GENOME.fa -o FILE.mdna
minidna info GENOME
minidna extract GENOME RECORD START END
minidna shell [--threads N] GENOME
```

GENOME is a FASTA file or a packed `.mdna` file, recognised by its content. k is 0 unless given. Patterns from `-p` are called p1, p2, …; those in a file have the first word after `>` as their name.

- **search** prints one line per hit, separated by tabs: `pattern record start end strand cost`. With `--count` instead one line per pattern: `pattern hits`. The number of threads never changes the output.
- **info** prints `record length` per record. **extract** prints the letters [START, END) of a record in one line, upper case, U as T, other letters kept.

## Stages

| Stage | What | Points to note |
|---|---|---|
| 1 | Scan, patterns up to 64 letters | works in the first version |
| 2 | FASTA as it comes, `--count`, errors | works in the first version |
| 3 | Long patterns, many errors, many patterns, `--threads` | works in the first version, but threads don't help yet |
| 4 | `pack`, `info`, `extract`; search on packed files | at most 0.26 bytes per letter plus 8 KB; the file is memory-mapped and opens at once |
| 5 | `pack --index`, search with a seed index | the same answers for **every** pattern and k; where the index can't help, scan |
| 6 | `--iupac`: patterns with R Y S W K M B D H V N | such a letter matches any of the letters it stands for; N in the genome still matches nothing |
| 7 | `--align`: a seventh column with the alignment | CIGAR along the record as written: `=` same, `X` changed, `I` only in the pattern, `D` only in the genome; any alignment with the right cost is fine |
| 8 | `shell`: one search per line, `LETTERS [K]` | see below |
| 9 | Damaged and random files | a checksum or careful checks; never a crash, even in the checking build |
| 10 | `--exact-start`, `--exact-end` | letters that must match, such as the NGG of a CRISPR guide; also in the library (`exact_start`, `exact_end` in `minidna_options`) and with `--align` |

**shell** loads the genome once and then reads lines from stdin, until `quit` or the end. Queries are called q1, q2, … (only valid ones count). It prints the hits like `search`, then `# 3 hits, 0.42 ms` (`1 hit`), and flushes. A bad line gives `# error: …` and the shell goes on; empty lines are ignored. On a terminal it also shows a prompt and the found letters with the differences in colour: this is where people *feel* how fast minidna is.

## Speed goals

Measured with `python3 tests/bench.py`, one thread, forward strand, `--all`; the whole run of minidna against the pure search time of the rivals, on the same machine in the same run.

| Goal | What | On |
|---|---|---|
| S1 | faster than Edlib on every benchmark | packed file, scan |
| S2 | as fast as Sassy | packed file, scan |
| S3 | twice as fast as Sassy | packed file, scan |
| S4 | 10 times faster than Sassy on `batch-23-k3` per pattern | packed file, scan |
| S5 | `read-100-k4` under 1 ms per pattern, `guide-23-k3` 20 times faster than Sassy | index |
| S6 | `--human`: search and pack within 8 GB of memory; `read-100-k4` under 5 ms per pattern | index |
| S7 | 61 guides of `tools/human.py` with `--exact-end 3`: with 3 to 5 errors at least twice as fast as without the rule, and never slower | packed file, scan |

An index may use up to 2 bytes per letter; smaller is better. Building it for 100 million letters should take under 30 seconds on 2 cores. These numbers are targets, not promises: if one turns out impossible, say why in `EXPERIMENTS.md`, with measurements.

## Afterwards: the library and minidb

When stages 1–10 pass and S1–S3 are reached: `./build.sh lib` makes `libminidna.a` with one public header, `src/minidna.h` (open a genome from a file or from memory, search with a callback per hit, close; no global state, no `exit`, no printing). It is the base for `dna_match()` in minidb. The change in minidb itself is not part of this repository.

## Build and checks

`./build.sh` makes `./minidna`, `./build.sh check` makes `./minidna-check` (address and undefined-behaviour sanitizers), `./build.sh portable`, `unit` and `threads` as described in the script. No warnings with gcc 12 or later and clang.

- `python3 tests/run.py` runs all public tests, `--quick` a part of them, `--check` with the checking build, `--seed random` with new cases.
- `python3 tests/bench.py` runs the benchmarks. `tools/setup.sh` gets the rivals and the real *E. coli* genome first.

## Alternatives

Important parts are **areas** with several methods that can be switched: `scan` (how letters are compared), `index` (how candidates are found), `packing` (how letters are stored) and others as needed. Each area has one small interface; the environment variable `MINIDNA_<AREA>=<method>` picks a method, and an unknown name is an error that lists the valid ones. The best method is the default. Methods that work and are not far slower stay, because a different machine or pattern may favour them.
