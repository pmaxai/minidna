#!/usr/bin/env python3
"""Do all ways of searching find the same hits for longer patterns with many errors, as in reads from a sequencer?
tools/fuzz.py mostly has short ones in tiny genomes. Pieces of the genome with random changes are searched by `auto` (with and
without an index, 1 to 4 threads), by `seeds` with random words, and by `planes`.
  tools/same.py BINARY GENOME.fa SEED SECONDS"""
import os, random, subprocess, sys, tempfile, time

binary, fasta, seed, seconds = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3], float(sys.argv[4])
r, end = random.Random(int(seed)), time.time() + seconds
genome = "".join(line.strip().upper() for line in open(fasta).read(20_000_000).splitlines() if not line.startswith(">"))


def change(piece, times):
    s = list(piece)
    for _ in range(times):
        i, what = r.randrange(len(s)), r.random()
        if what < .4: s[i] = r.choice("ACGT")
        elif what < .7 and len(s) > 20: del s[i]
        else: s.insert(i, r.choice("ACGT"))
    return "".join(c if c in "ACGT" else "A" for c in s)


def search(args, **env):
    p = subprocess.run([binary, "search", *args], capture_output=True, env=dict(os.environ, **env))
    return p.returncode, p.stdout


cases = hits = 0
with tempfile.TemporaryDirectory(prefix="minidna-same-") as d:
    while time.time() < end:
        size = min(r.choice([20_000, 200_000, 2_000_000]), len(genome))
        at = r.randrange(len(genome) - size + 1)
        text = genome[at:at + size]
        with open(d + "/g.fa", "w") as o: o.write(f">a\n{text[:size // 3]}\n>b\n{text[size // 3:]}\n")
        subprocess.run([binary, "pack", *(["--index"] if r.random() < .5 else []), d + "/g.fa", "-o", d + "/g.mdna"], check=True)
        m = r.choice([25, 40, 64, 65, 100, 150, 300, 1000, 2500])
        k = max(1, int(m * r.choice([.03, .08, .1, .12, .15, .2, .25])))
        count = r.choice([1, 5, 40]) if m >= 1000 else r.choice([1, 5, 60, 300])
        if m * count * size > 4e10: count = 5
        with open(d + "/p.fa", "w") as o:
            for i in range(count):
                from_ = r.randrange(size - m)
                piece = change(text[from_:from_ + m], r.randint(0, int(k * 1.2)))
                o.write(f">q{i}\n{piece if len(piece) > k else piece + 'A' * k}\n")
        args = ["-k", str(k), *(["--all"] if r.random() < .5 else []), "-f", d + "/p.fa", d + "/g.mdna"]
        words = f"{r.randint(7, 12)},{r.choice([1, 2])}"
        answers = {search(["--threads", str(r.choice([1, 2, 4])), *args]), search(args, MINIDNA_SCAN="seeds", MINIDNA_INDEX="none", MINIDNA_WORDS=words),
                   search(args, MINIDNA_SCAN="planes", MINIDNA_INDEX="none")}
        cases, hits = cases + 1, hits + min(answers)[1].count(b"\n")
        if len(answers) > 1 or min(answers)[0]:
            os.makedirs("fuzz-crashes", exist_ok=True)
            for f in ("p.fa", "g.mdna"): os.replace(f"{d}/{f}", f"fuzz-crashes/same-{f}")
            sys.exit(f"DIFFERENT: search {' '.join(args[:-3])} -f fuzz-crashes/same-p.fa fuzz-crashes/same-g.mdna, seeds with MINIDNA_WORDS={words}")
print(f"{cases} cases, {hits} hits, all the same")
