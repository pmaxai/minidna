#!/usr/bin/env python3
"""Benchmarks against Edlib and Sassy (run tools/setup.sh once to get them).

  python3 tests/bench.py [--quick] [--human] [--no-rivals] [--bin PATH] [--csv perf/results.csv]

minidna is timed from start to exit, as ms per pattern: with FASTA, with a
packed file and with an index (what the binary supports). The rivals are timed
for the search alone, with the genome already in memory, so minidna has the
harder task. One thread, forward strand, every end position (--all).
Answers are checked: against Sassy where it runs, and every planted pattern
must be found. Edlib only finds the best places, not all of them."""
import argparse, csv, datetime, os, subprocess, sys, tempfile, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT + "/.rivals")
# name, letters, errors, patterns, patterns with --quick
TASKS = [("guide-23-k3", 23, 3, 10, 5), ("read-100-k4", 100, 4, 10, 5), ("long-1000-k40", 1000, 40, 4, 2), ("batch-23-k3", 23, 3, 200, 100)]

def main():
    ap = argparse.ArgumentParser()
    for o in ("--quick", "--human", "--no-rivals"): ap.add_argument(o, action="store_true")
    ap.add_argument("--bin", default=ROOT + "/minidna"); ap.add_argument("--csv"); ap.add_argument("--only", help="part of a benchmark's name")
    a = ap.parse_args(); a.bin = os.path.abspath(a.bin)
    try:
        if a.no_rivals: raise ImportError
        import edlib, sassy
    except ImportError: edlib = sassy = None; print("without rivals (tools/setup.sh gets them)")
    cpu = next((l.split(":")[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")), "?") if os.path.exists("/proc/cpuinfo") else "?"
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip() or "none"
    print(f"{os.cpu_count()} cores, {cpu}, commit {commit}\n{'benchmark':32}{'method':14}{'ms/pattern':>12}{'hits':>10}  check")
    rows, wrong = [], 0
    with tempfile.TemporaryDirectory(prefix="minidna-bench-") as d:
        subprocess.run([os.environ.get("CC", "gcc"), "-O2", "-o", d + "/gen", ROOT + "/tests/gen.c"], check=True)
        genomes = []
        if os.path.exists(ROOT + "/data/ecoli.fa"): genomes.append(("ecoli", ROOT + "/data/ecoli.fa"))
        for name, n in [("synth10m", 10 ** 7)] if a.quick else [("synth100m", 10 ** 8)] + ([("synth3100m", 31 * 10 ** 8)] if a.human else []):
            with open(f"{d}/{name}.fa", "w") as o: subprocess.run([d + "/gen", "genome", "11", str(n), "24"], stdout=o, check=True)
            genomes.append((name, f"{d}/{name}.fa"))
        for gname, fa in genomes:
            files = [("fasta", fa)]
            for m, opt in (("packed", []), ("index", ["--index"])):
                out, t0 = f"{d}/{gname}-{m}.mdna", time.perf_counter()
                p = subprocess.run([a.bin, "pack", *opt, fa, "-o", out], capture_output=True)
                if p.returncode == 0:
                    files.append((m, out)); print(f"{gname + '/pack-' + m:32}{time.perf_counter() - t0:.2f} s, {os.path.getsize(out) / 1e6:.1f} MB")
            texts = None
            for tname, m, k, count, quick in TASKS:
                full = f"{gname}/{tname}"; count = quick if a.quick else count
                if a.only and a.only not in full: continue
                pf = f"{d}/p.fa"
                with open(pf, "w") as o: subprocess.run([d + "/gen", "patterns", "5", str(count), str(m), str(k // 2), fa], stdout=o, check=True)
                L = open(pf).read().split("\n"); pats = [(L[i][1:].split(), L[i + 1]) for i in range(0, len(L) - 1, 2)]
                def show(method, sec, hits, check):
                    print(f"{full:32}{method:14}{sec / count * 1000:12.3f}{hits:>10}  {check}", flush=True)
                    rows.append([datetime.datetime.now(datetime.timezone.utc).strftime("%F %T"), commit, os.cpu_count(), cpu, full, method, f"{sec / count * 1000:.4f}", hits, check])
                truth = None
                if sassy and "3100m" not in gname and (count <= 100 or gname == "ecoli" or a.human):
                    if texts is None:
                        texts, cur = [], None
                        for l in open(fa):
                            if l[0] == ">": cur = []; texts.append((l[1:].split()[0], cur))
                            else: cur.append(l.strip().upper())
                        texts = [(i, "".join(x).encode()) for i, x in texts]
                    s = sassy.Searcher("iupac" if "synth" in gname else "dna", rc=False); t0 = time.perf_counter()
                    found = [(h[0], i, s.search_all(p.encode(), x, k)) for h, p in pats for i, x in texts]; sec = time.perf_counter() - t0
                    # Sassy's iupac mode lets a pattern letter match N; SPEC.md does not
                    if "synth" in gname:
                        tx = dict(texts); found = [(q, i, [y for y in ys if b"N" not in tx[i][max(0, y.text_end - m - k):y.text_end]]) for q, i, ys in found]
                    truth = {(q, i, y.text_end): y.cost for q, i, ys in found for y in ys}; show("sassy", sec, len(truth), "")
                    if count <= 100:
                        t0 = time.perf_counter()
                        for _, p in pats:
                            for _, x in texts: edlib.align(p, x, mode="HW", task="distance", k=k)
                        show("edlib", time.perf_counter() - t0, "-", "best only")
                for method, f in files:
                    t0 = time.perf_counter()
                    p = subprocess.run([a.bin, "search", "--all", "--forward-only", "--threads", "1", "-k", str(k), "-f", pf, f], capture_output=True, text=True)
                    sec = time.perf_counter() - t0
                    hits = {}
                    for l in p.stdout.splitlines(): x = l.split("\t"); hits[x[0], x[1], int(x[3])] = int(x[5])
                    check = "ok" if p.returncode == 0 else f"exit code {p.returncode}"
                    lost = [h[0] for h, _ in pats if h[3] == "+" and not any((h[0], h[1], int(h[2]) + m + e) in hits for e in range(-k, k + 1))]
                    if lost: check = f"WRONG: planted {lost[:3]} not found"
                    elif truth is not None:
                        tx = dict(texts)
                        mine = {h: c for h, c in hits.items() if "synth" not in gname or b"N" not in tx[h[1]][max(0, h[2] - m - k):h[2]]}
                        if mine != truth: check = f"WRONG: {len(set(mine.items()) ^ set(truth.items()))} hits differ from Sassy"
                    wrong += check != "ok"; show("minidna-" + method, sec, len(hits), check)
    if a.csv and rows:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="") as o:
            w = csv.writer(o)
            if new: w.writerow("date commit cores cpu benchmark method ms_per_pattern hits check".split())
            w.writerows(rows)
    sys.exit(wrong > 0)
if __name__ == "__main__": main()
