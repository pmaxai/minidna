#!/usr/bin/env python3
"""Public tests. Answers come from tests/oracle.c, never from minidna itself.

  python3 tests/run.py [--quick] [--check] [--stage N] [--seed N|random] [-v] [--bin PATH]

--check uses ./minidna-check (sanitizers). --seed random makes new cases: a
right program passes with every seed. Failing cases are kept in /tmp/minidna-fail."""
import argparse, os, random, re, shutil, subprocess, sys, tempfile
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RC = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
SETS = dict(A="A", C="C", G="G", T="T", R="AG", Y="CT", S="CG", W="AT", K="GT", M="AC",
            B="CGT", D="AGT", H="ACT", V="ACG", N="ACGT")
class Fail(Exception): pass

def rc(s): return s.translate(RC)[::-1]
def dna(r, n, letters="ACGT"): return "".join(r.choices(letters, k=n))
def mutate(r, s, k):
    s = list(s)
    for _ in range(k):
        i, t = r.randrange(len(s)), r.randrange(3)
        if t == 0: s[i] = r.choice("ACGT")
        elif t == 1: s.insert(i, r.choice("ACGT"))
        elif len(s) > 1: del s[i]
    return "".join(s)
def text(r, n):
    """random, repetitive or low-complexity, so that ties and long runs appear"""
    kind = r.randrange(4)
    if kind == 0: return dna(r, n)
    if kind == 1: return (dna(r, r.randint(1, 7)) * n)[:n]
    if kind == 2: return dna(r, n, "AAAAC")
    out, unit = "", dna(r, r.randint(10, 60))
    while len(out) < n: out += mutate(r, unit, r.randrange(4)) if r.random() < .5 else dna(r, r.randint(1, 80))
    return out[:n]

class T:
    def __init__(s, a, tmp):
        s.bin, s.tmp, s.n, s.oracle = os.path.abspath(a.bin), tmp, 0, tmp + "/oracle"
        s.env = dict(os.environ, UBSAN_OPTIONS="halt_on_error=1")
    def path(s, name): s.n += 1; return f"{s.tmp}/{s.n}-{name}"
    def write(s, name, data):
        p = s.path(name)
        with open(p, "wb") as f: f.write(data if isinstance(data, bytes) else data.encode())
        return p
    def fasta(s, name, recs, width=70):
        return s.write(name, "".join(f">{i}\n" + "".join(q[a:a + width] + "\n" for a in range(0, len(q), width)) for i, q in recs))
    def run(s, *args, inp=None, code=0):
        try: p = subprocess.run([s.bin, *map(str, args)], input=inp, capture_output=True, timeout=120, env=s.env)
        except subprocess.TimeoutExpired: raise Fail("timeout: " + " ".join(map(str, args)))
        err = p.stderr.decode(errors="replace")
        if "Sanitizer" in err or "runtime error" in err: raise Fail("memory error:\n" + err[:3000])
        if p.returncode != code: raise Fail(f"exit code {p.returncode}, wanted {code}: {args}\n{err[:500]}")
        if code and not err.startswith("error: "): raise Fail("no 'error: …' line on stderr: " + err[:200])
        return p.stdout.decode()
    def want(s, g, p, k, mode="best", strands="both", kind="plain", exact=(0, 0)):
        return subprocess.run([s.oracle, g, p, str(k), mode, strands, kind, *map(str, exact)], capture_output=True, check=True).stdout.decode()
    def same(s, got, want, note=""):
        if got == want: return
        a, b = got.splitlines(), want.splitlines()
        i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        raise Fail(f"{note} line {i + 1}: got {a[i:i + 1]}, wanted {b[i:i + 1]} ({len(a)} lines, wanted {len(b)})")
    def search(s, g, p, k, r, plain_genome=None, extra=(), kind="plain", exact=(0, 0)):
        """one search in a random mode, against the oracle"""
        al, fw = r.random() < .5, r.random() < .3
        o = ["-k", k, "-f", p, *(["--all"] if al else []), *(["--forward-only"] if fw else []), *extra]
        w = s.want(plain_genome or g, p, k, "all" if al else "best", "fwd" if fw else "both", kind, exact)
        s.same(s.run("search", *o, g), w, " ".join(map(str, o)))
        return w

def case(t, r, lens, ks, recs=1, pats=1, n=400, iupac=False):
    g = [(f"c{i}", text(r, r.randint(0 if recs > 1 else 1, n))) for i in range(recs)]
    whole, p = max((q for _, q in g), key=len), []
    for i in range(pats):
        m = r.randint(*lens)
        a = r.randrange(max(1, len(whole) - m + 1))
        q = mutate(r, whole[a:a + m] or "A", r.randrange(ks[1] + 1)) if r.random() < .8 else dna(r, m)
        q = (q + dna(r, lens[0]))[:max(len(q), lens[0])]
        if r.random() < .5: q = rc(q)
        if iupac: q = "".join(r.choice([x for x in SETS if c in SETS[x]]) if r.random() < .2 else c for c in q)
        p.append((f"q{i}", q))
    k = min(r.randint(*ks), min(len(q) for _, q in p) - 1)
    return g, p, k

# --- stages: each yields (name, function(test, random)) ------------------------
def stage1(q):
    """exact scan: one pattern up to 64 letters, one record"""
    for i in range(30 if q else 150):
        def f(t, r): g, p, k = case(t, r, (1, 64), (0, 6)); t.search(t.fasta("g.fa", g), t.fasta("p.fa", p), k, r)
        yield f"scan_{i}", f
    for m in (1, 2, 63, 64):
        def f(t, r, m=m):
            g, p, k = case(t, r, (m, m), (0, min(3, m - 1))); t.search(t.fasta("g.fa", g), t.fasta("p.fa", p), k, r)
        yield f"length_{m}", f
    def f(t, r):
        g = t.fasta("g.fa", [("c", "TTACGTACGTTT")])
        hits = "".join(f"{i}\tc\t2\t8\t+\t0\n{i}\tc\t4\t10\t-\t0\n" for i in ("p1", "p2"))
        t.same(t.run("search", "-p", "ACGTAC", "-p", "acguac", g), hits)
    yield "p_option", f

def stage2(q):
    """FASTA as it comes: many records, N, case, U, CRLF, blank lines, empty records; errors"""
    for i in range(20 if q else 100):
        def f(t, r):
            g, p, k = case(t, r, (5, 40), (0, 4), recs=r.randint(2, 6), pats=2)
            dirty = []
            for a, s in g:
                s = list(s)
                for _ in range(r.randrange(4)):
                    if s: x = r.randrange(len(s)); s[x:x + r.randint(1, 5)] = r.choice(["N", "n", "NNNN", "R", "-", "u", "t"])
                dirty.append((a, "".join(c.lower() if r.random() < .3 else c for c in s)))
            nl, w = r.choice(["\n", "\r\n"]), r.choice([1, 7, 60, 10 ** 9])
            body = "".join(f">{a} some words{nl}" + "".join(s[x:x + w] + nl + (nl if r.random() < .1 else "") for x in range(0, len(s), w)) for a, s in dirty)
            if r.random() < .5: body = body.rstrip("\r\n")
            t.search(t.write("g.fa", body), t.fasta("p.fa", p), k, r)
        yield f"fasta_{i}", f
    for i in range(10):
        def f(t, r):
            g, p, k = case(t, r, (5, 30), (0, 3), recs=3, pats=4); a, b = t.fasta("g.fa", g), t.fasta("p.fa", p)
            w = t.want(a, b, k).splitlines()
            t.same(t.run("search", "--count", "-k", k, "-f", b, a), "".join(f"{n}\t{sum(x.split(chr(9))[0] == n for x in w)}\n" for n, _ in p))
        yield f"count_{i}", f
    bad = dict(no_genome=["-p", "ACGT"], no_pattern=["G"], empty_pattern=["-p", "", "G"], bad_letter=["-p", "ACXT", "G"],
               iupac_unasked=["-p", "ACNT", "G"], k_too_big=["-k", "4", "-p", "ACGT", "G"], k_negative=["-k", "-1", "-p", "ACGT", "G"],
               k_word=["-k", "two", "-p", "ACGT", "G"], missing_file=["-p", "ACGT", "/nonexistent.fa"], unknown=["--what", "-p", "ACGT", "G"],
               not_fasta=["-p", "ACGT", "X"], missing_value=["G", "-p"], bad_threads=["--threads", "0", "-p", "ACGT", "G"])
    for name, a in bad.items():
        def f(t, r, a=a):
            m = dict(G=t.fasta("g.fa", [("c", "ACGTACGT")]), X=t.write("x.fa", "hello\n>c\nACGT\n"))
            if t.run("search", *[m.get(x, x) for x in a], code=2): raise Fail("printed hits before an error")
        yield "error_" + name, f

def stage3(q):
    """long patterns, many errors, many patterns, thread counts"""
    for i in range(15 if q else 80):
        def f(t, r):
            m = r.choice([65, 100, 127, 128, 129, 200, 256, 500, 1000]); k = r.choice([0, 3, m // 20, m // 5, m // 2])
            g, p, k = case(t, r, (m, m), (k, k), recs=r.randint(1, 3), n=3000); t.search(t.fasta("g.fa", g), t.fasta("p.fa", p), k, r)
        yield f"long_{i}", f
    for i in range(5 if q else 25):
        def f(t, r):
            g, p, k = case(t, r, (15, 45), (0, 4), recs=3, pats=r.choice([20, 65, 130]), n=1500)
            t.search(t.fasta("g.fa", g), t.fasta("p.fa", p), k, r, extra=["--threads", r.randint(1, 5)])
        yield f"many_{i}", f

def packed(t, recs, *opt):
    g, out = t.fasta("g.fa", recs), t.path("g.mdna"); t.run("pack", *opt, g, "-o", out); return g, out
def stage4(q):
    """packed genomes: pack, search, extract, info, size"""
    for i in range(20 if q else 100):
        def f(t, r):
            g, p, k = case(t, r, (5, 80), (0, 5), recs=r.randint(1, 5), pats=2, n=1500)
            g = [(a, "".join(r.choice("NRYacgt") if r.random() < .02 else c for c in s)) for a, s in g]
            fa, m = packed(t, g); t.search(m, t.fasta("p.fa", p), k, r, plain_genome=fa)
            a, s = r.choice(g); x = r.randint(0, len(s)); y = r.randint(x, len(s))
            t.same(t.run("extract", m, a, x, y), s[x:y].upper() + "\n", "extract")
            t.same(t.run("info", m), "".join(f"{a}\t{len(s)}\n" for a, s in g), "info")
        yield f"pack_{i}", f
    def f(t, r):
        _, m = packed(t, [("a", dna(r, 400000)), ("b", dna(r, 1000) + "N" * 200000 + dna(r, 1000))])
        if os.path.getsize(m) > 402000 * .26 + 200000 * .26 + 8192: raise Fail(f"file too large: {os.path.getsize(m)} bytes")
    yield "size", f
    for name, a in dict(range=["a", 2, 99], backwards=["a", 3, 2], record=["zz", 0, 1]).items():
        yield "error_" + name, lambda t, r, a=a: t.run("extract", packed(t, [("a", "ACGTAC")])[1], *a, code=2)

def stage5(q):
    """seed index: the same answers as the scan"""
    for i in range(20 if q else 100):
        def f(t, r):
            m = r.choice([12, 20, 23, 50, 100, 150, 300]); k = r.choice([0, 1, 2, 3, m // 20, m // 8])
            g, p, k = case(t, r, (m, m + 5), (k, k), recs=r.randint(1, 4), pats=3, n=4000)
            g = [(a, "".join("N" if r.random() < .003 else c for c in s)) for a, s in g]
            fa, x = packed(t, g, "--index"); t.search(x, t.fasta("p.fa", p), k, r, plain_genome=fa)
        yield f"index_{i}", f
    for i in range(1 if q else 4):
        def f(t, r):
            fa, p = t.path("g.fa"), t.path("p.fa"); gen = t.tmp + "/gen"; s = r.randrange(10 ** 6)
            with open(fa, "w") as o: subprocess.run([gen, "genome", str(s), "300000", "3"], stdout=o, check=True)
            with open(p, "w") as o: subprocess.run([gen, "patterns", str(s), "12", "60", "4", fa], stdout=o, check=True)
            m = t.path("g.mdna"); t.run("pack", "--index", fa, "-o", m); t.search(m, p, 4, r, plain_genome=fa)
        yield f"genome_{i}", f

def stage6(q):
    """--iupac: patterns with R Y S W K M B D H V N"""
    for i in range(20 if q else 100):
        def f(t, r):
            g, p, k = case(t, r, (3, 150), (0, 4), recs=2, pats=3, n=1000, iupac=True)
            t.search(t.fasta("g.fa", g), t.fasta("p.fa", p), k, r, extra=["--iupac"], kind="iupac")
        yield f"iupac_{i}", f

def replay(cigar, pat, txt):
    i = j = cost = 0
    if not re.fullmatch(r"([1-9]\d*[=XID])+", cigar): raise Fail("bad CIGAR " + cigar)
    for n, op in re.findall(r"(\d+)(.)", cigar):
        for _ in range(int(n)):
            if op in "=X":
                if i >= len(pat) or j >= len(txt) or (txt[j] in SETS[pat[i]]) != (op == "="): raise Fail(f"wrong {op} in {cigar}")
            i += op != "D"; j += op != "I"; cost += op != "="
    if i != len(pat) or j != len(txt): raise Fail("CIGAR covers the wrong length: " + cigar)
    return cost
def stage7(q):
    """--align: a seventh column with the alignment"""
    for i in range(20 if q else 100):
        def f(t, r):
            g, p, k = case(t, r, (3, 200), (0, 12), recs=2, pats=2, n=1200); a, b = t.fasta("g.fa", g), t.fasta("p.fa", p)
            out = [x.split("\t") for x in t.run("search", "--align", "-k", k, "-f", b, a).splitlines()]
            t.same("".join("\t".join(x[:6]) + "\n" for x in out), t.want(a, b, k))
            for x in out:
                pt = dict(p)[x[0]]
                if len(x) != 7 or replay(x[6], pt if x[4] == "+" else rc(pt), dict(g)[x[1]][int(x[2]):int(x[3])]) != int(x[5]): raise Fail(f"alignment of the wrong cost: {x}")
        yield f"align_{i}", f

def stage8(q):
    """minidna shell: one search per line"""
    for i in range(5 if q else 20):
        def f(t, r):
            g, p, k = case(t, r, (5, 60), (0, 4), recs=2, pats=5, n=1000); a = t.fasta("g.fa", g)
            out = t.run("shell", a, inp=("".join(f"{s} {k}\n" for _, s in p) + "ACXX 1\n\nACGTACGT\nquit\nACGT\n").encode())
            parts = re.split(r"^#.*\n", out, flags=re.M); marks = re.findall(r"^# (.*)$", out, re.M)
            q2 = [(f"q{n + 1}", s) for n, (_, s) in enumerate(p)]
            w = t.want(a, t.fasta("p.fa", q2), k).splitlines(True)
            for n, (name, _) in enumerate(q2):
                mine = [x for x in w if x.startswith(name + "\t")]
                t.same(parts[n], "".join(mine), f"query {n + 1}")
                if not re.fullmatch(rf"{len(mine)} hits?, [\d.]+ ms", marks[n]): raise Fail("bad summary line: " + marks[n])
            if len(marks) != len(p) + 2 or not marks[len(p)].startswith("error: "): raise Fail(f"wrong lines after the searches: {marks[len(p):]}")
        yield f"shell_{i}", f

def stage9(q):
    """damaged and random input: an error or an answer, never a crash"""
    for i in range(30 if q else 200):
        def f(t, r):
            _, m = packed(t, [("a", dna(r, 3000)), ("b", "NN" + dna(r, 500))], *(["--index"] if i % 2 else []))
            b = bytearray(open(m, "rb").read())
            if r.random() < .4: b = b[:r.randrange(len(b))]
            else:
                for _ in range(r.randint(1, 8)): b[r.randrange(min(len(b), r.choice([64, 512, 10 ** 9])))] = r.randrange(256)
            try: p = subprocess.run([t.bin, "search", "-k", "2", "-p", dna(r, 30), t.write("bad.mdna", bytes(b))], capture_output=True, timeout=60, env=t.env)
            except subprocess.TimeoutExpired: raise Fail("timeout on a damaged file")
            if p.returncode not in (0, 2) or b"Sanitizer" in p.stderr or b"runtime error" in p.stderr: raise Fail(f"exit code {p.returncode}\n{p.stderr.decode(errors='replace')[:3000]}")
        yield f"damaged_{i}", f
    def f(t, r):
        for _ in range(20):
            p = subprocess.run([t.bin, "search", "-p", "ACGT", t.write("x", bytes(r.randrange(256) for _ in range(r.randrange(400))))], capture_output=True, timeout=60, env=t.env)
            if p.returncode not in (0, 2) or b"Sanitizer" in p.stderr or b"runtime error" in p.stderr: raise Fail(f"exit code {p.returncode}")
    yield "random_bytes", f
def stage10(q):
    """--exact-start, --exact-end: letters that must match, such as the NGG of a CRISPR guide"""
    def opts(a, b): return ([*(["--exact-start", a] if a else []), *(["--exact-end", b] if b else [])])
    for i in range(30 if q else 150):
        def f(t, r):
            m = r.choice([4, 12, 23, 24, 40, 64, 65, 100, 200]); a, b = r.choice([(0, 3), (4, 0), (0, 1), (2, 2), (3, 5), (0, m // 2), (m // 2, 0), (0, m - 1)])
            a, b = min(a, m - 1), min(b, m - 1 - min(a, m - 1)); iu = r.random() < .6
            g, p, k = case(t, r, (m, m), (0, min(6, m - a - b - 1)), recs=r.randint(1, 3), pats=r.randint(1, 4), n=1500, iupac=iu)
            p = [(x, y[:m]) for x, y in p]; k = min(k, m - a - b - 1)
            g = [(x, "".join("N" if r.random() < .003 else c for c in s)) for x, s in g]
            fa = t.fasta("g.fa", g); o = [*opts(a, b), *(["--iupac"] if iu else []), "--threads", r.randint(1, 3)]; x = fa
            if r.random() < .7: _, x = packed(t, g, *(["--index"] if r.random() < .5 else []))
            t.search(x, t.fasta("p.fa", p), k, r, plain_genome=fa, extra=o, kind="iupac" if iu else "plain", exact=(a, b))
        yield f"exact_{i}", f
    for i in range(4 if q else 15):
        def f(t, r):  # guides with NGG behind them (Cas9) or TTTV before them (Cas12a)
            fa, p, s, k = t.path("g.fa"), t.path("p.fa"), r.randrange(10 ** 6), r.randint(1, 4)
            with open(fa, "w") as o: subprocess.run([t.tmp + "/gen", "genome", str(s), "200000", "3"], stdout=o, check=True)
            with open(p, "w") as o: subprocess.run([t.tmp + "/gen", "patterns", str(s), "8", "20", str(k), fa], stdout=o, check=True)
            cas9 = r.random() < .5; L = open(p).read().split()
            seqs = [x for x in L if set(x) <= set("ACGT") and len(x) >= 15]
            pf = t.fasta("guides.fa", [(f"q{n}", x + "NGG" if cas9 else "TTTV" + x) for n, x in enumerate(seqs)]); ex = (0, 3) if cas9 else (4, 0)
            _, x = packed(t, [(b.split("\n")[0].split()[0], "".join(b.split("\n")[1:])) for b in open(fa).read().split(">")[1:]], *(["--index"] if i % 2 else []))
            t.search(x, pf, k, r, plain_genome=fa, extra=[*opts(*ex), "--iupac"], kind="iupac", exact=ex)
        yield f"guides_{i}", f
    for i in range(5 if q else 20):
        def f(t, r):
            g, p, k = case(t, r, (12, 60), (0, 5), recs=2, pats=2, n=1500); a, b = r.choice([(0, 3), (4, 0), (2, 3)]); fa, pf = t.fasta("g.fa", g), t.fasta("p.fa", p)
            out = [x.split("\t") for x in t.run("search", "--align", *opts(a, b), "-k", k, "-f", pf, fa).splitlines()]
            t.same("".join("\t".join(x[:6]) + "\n" for x in out), t.want(fa, pf, k, exact=(a, b)))
            for x in out:
                pt = dict(p)[x[0]]; c = "".join(n * int(z) for z, n in re.findall(r"(\d+)(.)", x[6])); l, h = (a, b) if x[4] == "+" else (b, a)
                if replay(x[6], pt if x[4] == "+" else rc(pt), dict(g)[x[1]][int(x[2]):int(x[3])]) != int(x[5]) or c[:l] != "=" * l or c[len(c) - h:] != "=" * h: raise Fail(f"wrong alignment: {x}")
        yield f"align_{i}", f
    for name, a in dict(k_too_big=["--exact-end", 3, "-k", 5, "-p", "ACGTACGT"], all_exact=["--exact-start", 4, "--exact-end", 4, "-p", "ACGTACGT"],
                        negative=["--exact-end", -1, "-p", "ACGTACGT"], word=["--exact-start", "x", "-p", "ACGTACGT"]).items():
        yield "error_" + name, lambda t, r, a=a: t.run("search", *a, t.fasta("g.fa", [("c", "ACGTACGTACGT")]), code=2)
STAGES = [stage1, stage2, stage3, stage4, stage5, stage6, stage7, stage8, stage9, stage10]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--quick", action="store_true"); ap.add_argument("--check", action="store_true")
    ap.add_argument("--stage", type=int); ap.add_argument("--seed", default="1"); ap.add_argument("-v", action="store_true"); ap.add_argument("--bin")
    a = ap.parse_args(); a.bin = a.bin or ROOT + ("/minidna-check" if a.check else "/minidna")
    if a.seed == "random": a.seed = str(random.SystemRandom().randrange(10 ** 9)); print("seed", a.seed)
    if not os.path.exists(a.bin): sys.exit(f"{a.bin} is missing: run ./build.sh")
    bad = 0; keep = "/tmp/minidna-fail"; shutil.rmtree(keep, ignore_errors=True)
    with tempfile.TemporaryDirectory(prefix="minidna-") as top:
        for x in ("oracle", "gen"): subprocess.run([os.environ.get("CC", "gcc"), "-O2", "-o", f"{top}/{x}", f"{ROOT}/tests/{x}.c"], check=True)
        for n, st in enumerate(STAGES, 1):
            if a.stage and n != a.stage: continue
            ok = total = 0; fails = []
            for name, f in st(a.quick):
                t = T(a, top); t.tmp = f"{top}/{n}-{name}"; os.mkdir(t.tmp); os.symlink(top + "/gen", t.tmp + "/gen"); total += 1
                try: f(t, random.Random(f"{a.seed}/{n}/{name}")); ok += 1; shutil.rmtree(t.tmp)
                except Fail as e:
                    fails.append((name, str(e)))
                    if len(fails) <= 5: shutil.copytree(t.tmp, f"{keep}/stage{n}-{name}", symlinks=True)
                    shutil.rmtree(t.tmp)
            bad += total - ok; print(f"stage{n} {ok}/{total}  {st.__doc__}", flush=True)
            for name, e in fails[:None if a.v else 2]: print(f"  FAIL {name}: {e}")
            if not a.v and len(fails) > 2: print(f"  … {len(fails) - 2} more (-v shows all)")
    sys.exit(bad > 0)
if __name__ == "__main__": main()
