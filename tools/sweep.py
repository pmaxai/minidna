#!/usr/bin/env python3
"""Does the cost model pick the fastest scan method? Times each one and `auto`
(both strands, best of 5, fewer if it takes long) for many kinds of pattern, and marks where `auto` is
more than 15% behind the best, or once took far longer than usual.
  tools/sweep.py BINARY GENOME.mdna GENOME.fa [avx2,sse,...]
For anything but the best instructions, use a binary of `./build.sh portable`."""
import os, subprocess, sys, tempfile, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
binary, genome, fasta = sys.argv[1:4]
levels = sys.argv[4].split(",") if len(sys.argv) > 4 else ["best"]
METHODS = ("seeds", "nibbles", "triples", "lanes", "planes", "bounds")
# letters, errors, patterns
CASES = [(10, 1, 1), (12, 2, 1), (12, 1, 1), (12, 0, 1), (8, 0, 1), (14, 2, 1), (16, 2, 1), (16, 3, 1), (18, 1, 3), (20, 3, 1), (20, 4, 1),
         (20, 2, 3), (23, 3, 1), (23, 3, 3), (23, 3, 5), (23, 3, 10), (23, 4, 1), (24, 5, 1), (28, 2, 5), (32, 4, 1), (36, 4, 3),
         (50, 5, 1), (50, 5, 5), (64, 8, 1), (80, 8, 3), (100, 4, 5), (100, 10, 1), (100, 10, 3), (150, 15, 1), (200, 20, 1),
         (500, 20, 1), (1000, 40, 1), (12, 3, 1), (14, 3, 1), (16, 4, 5), (30, 7, 1), (50, 10, 1), (64, 14, 1), (100, 25, 1), (300, 60, 3), (1000, 200, 1)]
# batches, which take longer; with NGG behind every pattern if there is a fourth value
BATCHES = [(16, 4, 32), (20, 5, 64), (23, 5, 8), (23, 5, 64), (23, 6, 8), (23, 6, 64), (26, 6, 64), (28, 7, 64), (50, 10, 64), (23, 4, 200), (20, 5, 200),
           (20, 3, 8, "NGG"), (20, 4, 8, "NGG"), (20, 5, 8, "NGG"), (20, 3, 61, "NGG"), (20, 4, 61, "NGG"), (20, 5, 61, "NGG"), (20, 6, 61, "NGG"), (20, 3, 500, "NGG"), (20, 4, 500, "NGG")]
# long reads with many errors, as many at once as there are from one small genome
READS = [(300, 30, 300), (300, 45, 300), (1000, 80, 300), (1000, 120, 300), (1000, 150, 300), (1000, 200, 100), (2000, 200, 300), (5000, 400, 60), (5000, 600, 60), (5000, 750, 60)]


def methods(m, n, behind):
    """without those that would take very long and are never the best"""
    if n <= 10 and not behind: return METHODS if m <= 32 else METHODS[:5]
    return ("seeds", "planes", "bounds") if m <= 32 else ("seeds", "planes")


def measure(method, k, level, patterns, behind):
    env = dict(os.environ, MINIDNA_SCAN=method, MINIDNA_CPU=level, MINIDNA_INDEX="none")
    all_ms = []
    for _ in range(5):
        start = time.perf_counter()
        subprocess.run([binary, "search", "--count", "--all", "-k", str(k), *(["--iupac", "--exact-end", str(len(behind))] if behind else []), "-f", patterns, genome], stdout=subprocess.DEVNULL, env=env, check=True)
        all_ms.append((time.perf_counter() - start) * 1e3)
        if sum(all_ms) > 2000: break
    if method == "auto" and max(all_ms) > 3 * min(all_ms) + 5: print(f"auto took {min(all_ms):.1f} to {max(all_ms):.1f} ms: does it always choose the same?")
    return min(all_ms)


with tempfile.TemporaryDirectory(prefix="minidna-sweep-") as d:
    subprocess.run([os.environ.get("CC", "gcc"), "-O2", "-o", d + "/gen", ROOT + "/tests/gen.c"], check=True)
    wrong = 0
    for m, k, n, *behind in CASES + BATCHES + READS:
        behind = "".join(behind)
        with open(d + "/p.fa", "w") as o:
            subprocess.run([d + "/gen", "patterns", "5", str(n), str(m), str(k // 2) if (m, k, n) in READS else "1", fasta], stdout=o, check=True)
        if behind:
            lines = open(d + "/p.fa").read().split("\n")
            open(d + "/p.fa", "w").write("\n".join(x + behind if x and x[0] != ">" else x for x in lines))
        for level in levels:
            those = methods(m, n, behind)
            ms = {x: measure(x, k, level, d + "/p.fa", behind) for x in those + ("auto",)}
            least = min(ms[x] for x in those)
            slow = ms["auto"] > least * 1.15 + .4
            wrong += slow
            print(f"{m:5} letters {k:3} errors {n:3} patterns  {level:6}{behind:4}" + "".join(f"{x:>9} {t:7.1f}" for x, t in ms.items()) +
                  (f"   <-- {ms['auto'] / least:.2f}" if slow else ""), flush=True)
    print(f"auto was behind in {wrong} of {len(CASES + BATCHES + READS) * len(levels)} cases")
