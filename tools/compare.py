#!/usr/bin/env python3
"""Shows where minidna is faster or slower than other exact DNA search tools.

  python3 tools/compare.py             the normal comparison, a few minutes
  python3 tools/compare.py --quick     a smaller genome, under a minute
  python3 tools/compare.py --genome my.fa     with a genome of your own

It builds minidna and gets Sassy, Edlib and the E. coli genome by itself.
Needs: gcc, git, python3 with pip.

Made to be fair: every tool has the genome in memory and is timed only for the
search, with the same pattern, one thread, forward strand. Each time is the
median of 3 patterns, for each the best of 3 runs. minidna and Sassy report
every place, and their answers are compared; Edlib only finds the best places,
which is less work. Python itself is the rival for searches without errors."""
import argparse, os, random, statistics, subprocess, sys, tempfile, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT + "/.rivals")

# Times searches through minidna's library. stdin: "runs errors patterns", then
# the patterns; stdout: seconds of the best run, then "pattern end errors".
HELPER = r"""
#include "minidna.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
typedef struct { long long n, cap; long long (*h)[3]; } Hits;
static bool on_hit(void *ctx, int64_t p, const minidna_hit *h) {
    Hits *x = ctx;
    if (x->n == x->cap && !(x->h = realloc(x->h, (size_t)(x->cap = x->cap * 2 + 1024) * sizeof *x->h))) exit(3);
    x->h[x->n][0] = p; x->h[x->n][1] = h->end; x->h[x->n++][2] = h->errors;
    return true;
}
static bool on_one(void *ctx, const minidna_hit *h) { return on_hit(ctx, 0, h); }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec; }
int main(int argc, char **argv) {
    char err[256]; int runs, n; long long k;
    minidna *g = argc == 2 ? minidna_open(argv[1], err, sizeof err) : NULL;
    if (!g) { fprintf(stderr, "%s\n", err); return 2; }
    while (scanf("%d %lld %d", &runs, &k, &n) == 3) {
        const char **p = malloc((size_t)n * sizeof *p);
        for (int i = 0; i < n; i++) { char *s = malloc(20001); if (scanf("%20000s", s) != 1) return 2; p[i] = s; }
        minidna_options o = {.errors = k, .all = true, .forward_only = true, .threads = 1};
        Hits x = {0}; double best = 1e9;
        for (int r = 0; r < runs; r++) {
            x.n = 0; double t = now();
            minidna_result e = n == 1 ? minidna_search(g, p[0], -1, &o, on_one, &x, err, sizeof err)
                                      : minidna_search_many(g, p, n, &o, on_hit, &x, err, sizeof err);
            t = now() - t; if (t < best) best = t;
            if (e != MINIDNA_OK) { fprintf(stderr, "%s\n", err); return 2; }
        }
        printf("%.9f %lld\n", best, x.n);
        for (long long i = 0; i < x.n; i++) printf("%lld %lld %lld\n", x.h[i][0], x.h[i][1], x.h[i][2]);
        fflush(stdout);
        for (int i = 0; i < n; i++) free((void *)p[i]);
        free(p); free(x.h);
    }
    minidna_close(g);
    return 0;
}
"""
# what it is like, letters, errors allowed, patterns searched at once
CASES = [("exact word", 20, 0, 1), ("very short", 12, 1, 1), ("CRISPR guide", 23, 3, 1), ("guide, many errors", 23, 6, 1),
         ("short read", 100, 4, 1), ("read, more errors", 100, 10, 1), ("read, 25% errors", 100, 25, 1),
         ("long piece", 1000, 40, 1), ("long, 20% errors", 1000, 200, 1), ("100 guides at once", 23, 3, 100)]
COLOR = sys.stdout.isatty() and "NO_COLOR" not in os.environ
def paint(s, c): return f"\033[{c}m{s}\033[0m" if COLOR else s

def sh(cmd, what, **kw):
    p = subprocess.run(cmd, cwd=ROOT, stderr=subprocess.PIPE, **kw)
    if p.returncode: sys.exit(f"{what} failed:\n{p.stderr.decode(errors='replace')[-2000:]}")
def ms(s):
    if s is None: return "-"
    x = s * 1000
    return f"{x * 1000:.1f} µs" if x < .1 else f"{x:.2f} ms" if x < 10 else f"{x:.0f} ms" if x < 10000 else f"{x / 1000:.0f} s"
def best(f, runs=3):
    """the best of several runs, fewer if it takes long"""
    low, spent, out = 1e9, 0, None
    for _ in range(runs):
        t = time.perf_counter(); out = f(); t = time.perf_counter() - t; low = min(low, t); spent += t
        if spent > 4: break
    return low, out
def times(x): return f"{x:.0f}x" if x >= 10 else f"{x:.1f}x"
def verdict(mine, other, star):
    r = other / mine
    return (f"{times(r)} faster{star}", "32") if r >= 1.1 else (f"{times(1 / r)} SLOWER{star}", "31") if r <= 1 / 1.1 else ("about the same" + star, "33")

class Minidna:
    def __init__(s, helper, path): s.p = subprocess.Popen([helper, path], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    def search(s, pats, k):
        s.p.stdin.write(f"3 {k} {len(pats)}\n" + "\n".join(pats) + "\n"); s.p.stdin.flush()
        l = s.p.stdout.readline().split()
        if len(l) != 2: sys.exit("minidna failed")
        return float(l[0]), [tuple(map(int, s.p.stdout.readline().split())) for _ in range(int(l[1]))]
    def close(s): s.p.stdin.close(); s.p.wait()

def samples(r, text, m, errors, count):
    """pieces of the genome with some errors, so that there is something to find"""
    out = []
    while len(out) < count:
        a = r.randrange(len(text) - m + 1); p = list(text[a:a + m].decode())
        if set(p) - set("ACGT"): continue
        for _ in range(errors // 2): p[r.randrange(m)] = r.choice("ACGT")
        out.append("".join(p))
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true"); ap.add_argument("--genome", metavar="FILE.fa"); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if a.genome: a.genome = os.path.abspath(a.genome)
    print("Building minidna and getting the other tools …", flush=True)
    sh(["./build.sh"], "Building minidna", stdout=subprocess.DEVNULL); sh(["./build.sh", "lib"], "Building the library", stdout=subprocess.DEVNULL)
    sh(["tools/setup.sh"], "Getting the other tools", stdout=subprocess.DEVNULL)
    import edlib, sassy
    cpu = next((l.split(":")[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")), "?") if os.path.exists("/proc/cpuinfo") else "?"
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    print(f"minidna {commit}, {cpu}, one thread")
    r, score, wrong = random.Random(a.seed), [0, 0, 0], 0
    with tempfile.TemporaryDirectory(prefix="minidna-compare-") as d:
        open(d + "/h.c", "w").write(HELPER)
        sh(["gcc", "-O2", "-Isrc", "-o", d + "/helper", d + "/h.c", "libminidna.a", "-lm", "-lpthread"], "Building the timer")
        if a.genome: genomes = [(os.path.basename(a.genome), a.genome)]
        else:
            n = 10 if a.quick else 100
            sh(["gcc", "-O2", "-o", d + "/repeats", "tools/repeats.c", "-lm"], "Building the generator")
            with open(d + "/big.fa", "w") as o: sh([d + "/repeats", "1", str(n * 10 ** 6), "1"], "Making the genome", stdout=o)
            small = open(ROOT + "/data/ecoli.fa").read().split("\n", 1)[1].replace("\n", "")[:10000]
            open(d + "/small.fa", "w").write(">gene\n" + small + "\n")
            genomes = [("a short piece of E. coli", d + "/small.fa"), ("E. coli bacterium", ROOT + "/data/ecoli.fa"), ("made up, with repeats like a mammal's", d + "/big.fa")]
        for name, fa in genomes:
            recs = [x.split("\n", 1) for x in open(fa).read().upper().split(">")[1:]]
            text = max(("".join(x[1].split()) for x in recs), key=len).replace("U", "T").encode(); del recs
            open(d + "/g.fa", "wb").write(b">g\n" + text + b"\n")
            plain = not text.translate(None, b"ACGT")
            took = []
            for f, o in (("scan", []), ("index", ["--index"])):
                t = time.perf_counter(); sh(["./minidna", "pack", *o, d + "/g.fa", "-o", f"{d}/{f}.mdna"], "Packing"); took.append(time.perf_counter() - t)
            print(f"\n{paint(name, '1')}: {len(text):,} letters" + ("" if a.genome is None else " (its longest sequence)") + f"; making the index once took {took[1]:.2f} s")
            head = f"{'search':20}{'letters':>8}{'errors':>7}{'places':>9} |{'minidna':>9}{'+ index':>9} |{'Sassy':>9}{'Edlib':>9}{'Python':>9} | {'without index':16}{'with index':16}"
            print(head + "\n" + "-" * len(head))
            tools = [Minidna(d + "/helper", f"{d}/{f}.mdna") for f in ("scan", "index")]
            sa = sassy.Searcher("dna" if plain else "iupac", rc=False); many = sassy.Searcher("iupac", rc=False)
            for what, m, k, count in CASES:
                if m * 2 > len(text): continue
                col, places = [[], [], [], [], []], []
                for _ in range(3 if count == 1 else 1):
                    pats = samples(r, text, m, k, count)
                    t0, hits = tools[0].search(pats, k); t1, hits1 = tools[1].search(pats, k); col[0].append(t0); col[1].append(t1); places.append(len(hits))
                    t, found = best(lambda: [sa.search_all(p.encode(), text, k) for p in pats])
                    if count > 1:  # its own mode for many patterns; it reports fewer places, so only its time counts
                        t = min(t, best(lambda: many.search_many([p.encode() for p in pats], [text], k, 1, "batch_patterns"))[0])
                    col[2].append(t)
                    theirs = {(i, x.text_end, x.cost) for i, y in enumerate(found) for x in y}; mine = set(hits)
                    if not plain:  # Sassy lets other letters in the genome match, minidna doesn't
                        ok = lambda e: not text[max(0, e - m - k):e].translate(None, b"ACGT")
                        theirs, mine = {x for x in theirs if ok(x[1])}, {x for x in mine if ok(x[1])}
                    if hits != hits1 or theirs != mine: wrong += 1; print(paint(f"  DIFFERENT ANSWERS for {pats[0][:60]} with {k} errors", "31"))
                    if count == 1: col[3].append(best(lambda: edlib.align(pats[0], text, mode="HW", task="distance", k=k), 2)[0])
                    if k == 0 and count == 1:
                        def find(p=pats[0].encode()):
                            i, n = text.find(p), 0
                            while i >= 0: n += 1; i = text.find(p, i + 1)
                        col[4].append(best(find)[0])
                c = [statistics.median(x) if x else None for x in col]; rival = min(x for x in c[2:] if x is not None)
                v = [verdict(x, rival, "*" if rival == c[3] else "") for x in c[:2]]; score[0 if v[0][1] == "32" else 2 if v[0][1] == "31" else 1] += 1
                print(f"{what:20}{m:8}{k:7}{int(statistics.median(places)):9,} |{ms(c[0]):>9}{ms(c[1]):>9} |{ms(c[2]):>9}{ms(c[3]):>9}{ms(c[4]):>9} | " + "".join(paint(f"{x:16}", y) for x, y in v), flush=True)
            for t in tools: t.close()
    print("\n* than Edlib, which only finds the best places. The others report all of them.")
    print(f"Without an index, against the fastest other tool: faster in {score[0]} searches, about the same in {score[1]}, slower in {score[2]}.")
    print(paint("Different answers in %d searches!" % wrong, "31") if wrong else "minidna and Sassy gave exactly the same answers in every search.")
    sys.exit(wrong > 0)
if __name__ == "__main__": main()
