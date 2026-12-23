# Usage

The examples use this file:

```
$ cat demo.fa
>demo a small example
TTACGTACGTTTGACCANNNNACGTGCGTTT
>second
GGGTACGTACCC
```

A genome can be a FASTA file or a packed `.mdna` file everywhere; minidna looks at the content, not at the name. Errors go to stderr with exit code 2.

## search

`minidna search [-k N] [--all] [--forward-only] [--count] [--threads N] [--iupac] [--align] [--exact-start N] [--exact-end N] (-p LETTERS | -f PATTERNS.fa)... GENOME`

Prints pattern, record, start, end, strand and number of errors. Positions count from 0, the end is not included, and both strands count along the record as written. An error is one changed, missing or extra letter; `-k` says how many are allowed (0 if not given).

```
$ minidna search -k 1 -p ACGTACC demo.fa
p1	demo	2	8	+	1
p1	demo	4	10	-	1
p1	second	1	8	-	0
p1	second	4	11	+	0
```

Of neighbouring ends only the best is shown. `--all` shows every end, `--forward-only` leaves out the minus strand:

```
$ minidna search -k 1 --all --forward-only -p ACGTACC demo.fa
p1	demo	2	8	+	1
p1	demo	2	9	+	1
p1	second	4	10	+	1
p1	second	4	11	+	0
p1	second	4	12	+	1
```

`-f` reads patterns from a FASTA file, and `--count` only counts (`pats.fa` holds `guide` with ACGTACC and `probe` with TGGTC). Many patterns in one call are much faster than many calls.

```
$ minidna search -k 1 --count -f pats.fa demo.fa
guide	4
probe	1
```

`--iupac` allows R Y S W K M B D H V N in patterns. An N in the genome still matches nothing.

```
$ minidna search --iupac -p ACGTRC demo.fa
p1	demo	2	8	+	0
p1	demo	4	10	-	0
p1	demo	21	27	+	0
p1	second	2	8	-	0
p1	second	4	10	+	0
```

`--align` adds the alignment along the record: `=` same, `X` changed, `I` only in the pattern, `D` only in the genome.

```
$ minidna search -k 1 --align -p ACGTACC demo.fa
p1	demo	2	8	+	1	5=1I1=
p1	demo	4	10	-	1	1I6=
p1	second	1	8	-	0	7=
p1	second	4	11	+	0	7=
```

`--exact-start N` and `--exact-end N` say that the first or last N letters of every pattern allow no error: each has to match its own letter, one beside the other, and errors may only lie between them. `-k` has to be smaller than the number of letters between them.

```
$ minidna search -k 1 --exact-end 3 -p ACGTACC demo.fa
p1	second	1	8	-	0
p1	second	4	11	+	0
```

This is the way to search for CRISPR guides: with the NGG of Cas9 at the end `--iupac --exact-end 3`, with the TTTV of Cas12a in front `--iupac --exact-start 4`. With 4 or more errors it is also up to twice as fast.

`--threads N` uses N threads; the output stays the same.

## pack

`minidna pack [--index] GENOME.fa -o FILE.mdna` writes a file with 2 bits per letter that opens at once. With `--index` it also holds a seed index, about 1.2 bytes per letter, which makes most searches much faster. A packed file can be packed again to add or remove the index.

```
$ minidna pack --index demo.fa -o demo.mdna
```

## info and extract

```
$ minidna info demo.mdna
demo	31
second	12
$ minidna extract demo.mdna demo 14 26
CCANNNNACGTG
```

## shell

`minidna shell [--threads N] GENOME` loads the genome once and then answers one search per line: the letters and, if wanted, the number of errors. `quit` ends it. On a terminal it also shows the letters it found, with the differences in colour. If the genome has no index, one is built in memory as soon as the searches have taken about as long as that takes (genomes up to 500 million letters; 1.2 bytes per letter); from then on they are faster.

```
$ printf 'ACGTACC 1\nACXT\nquit\n' | minidna shell demo.mdna
q1	demo	2	8	+	1
q1	demo	4	10	-	1
q1	second	1	8	-	0
q1	second	4	11	+	0
# 4 hits, 0.03 ms
# error: pattern q2 holds 'X'; it may only hold A, C, G, T and U
```
