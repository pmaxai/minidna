"""See tools/fuzz.sh. Half of the damaged .mdna files get right checksums again,
so that the damage reaches the code behind them. An answer from such a file may
be anything; it only must not crash."""
import os, random, shutil, struct, subprocess, sys, tempfile, time

BIN, M = os.path.abspath(os.environ.get("BIN", "minidna-check")), (1 << 64) - 1
HEAD_FIELDS = 17  # 8-byte fields before head_sum in FileHeader (src/mdna.c)


def checksum(b):
    h = 0x9E3779B97F4A7C15 ^ len(b)
    whole = len(b) // 8 * 8
    for (w,) in struct.iter_unpack("<Q", b[:whole]):
        h = (h ^ w) * 0xBF58476D1CE4E5B9 & M
        h ^= h >> 29
    for c in b[whole:]:
        h = (h ^ c) * 0x94D049BB133111EB & M
    return h ^ h >> 32


def sign(b):
    """right checksums for a changed file"""
    if len(b) < 192:
        return b
    at, size = struct.unpack_from("<QQ", b, 40)
    struct.pack_into("<Q", b, 8, len(b))
    if at + size <= len(b):
        struct.pack_into("<Q", b, 56, checksum(bytes(b[at:at + size])))
    struct.pack_into("<Q", b, HEAD_FIELDS * 8, checksum(bytes(b[:HEAD_FIELDS * 8])))
    return b


def damage(r, b):
    b = bytearray(b)
    for _ in range(r.randint(1, 6)):
        if not b:
            break
        i, what = r.randrange(min(len(b), r.choice([64, 200, 10 ** 9]))), r.randrange(6)
        if what == 0: b[i] = r.randrange(256)
        elif what == 1: b[i] ^= 1 << r.randrange(8)
        elif what == 2: b[i // 8 * 8:i // 8 * 8 + 8] = struct.pack("<Q", r.choice([0, 1, M, 1 << 63, len(b), len(b) * 4, r.randrange(1 << 32)]))
        elif what == 3: del b[i:i + r.randint(1, 40)]
        elif what == 4: b[i:i] = bytes(r.randrange(256) for _ in range(r.randint(1, 40)))
        else: del b[i:]
    return b


def dna(r, n): return "".join(r.choices(r.choice(["ACGT", "AC", "A", "ACGTN", "acgtuNRY-"]), k=n))


def fasta(r):
    out = ""
    for i in range(r.randrange(5)):
        s, w = dna(r, r.randrange(r.choice([5, 100, 3000]))), r.choice([1, 60, 10 ** 6])
        out += f">{r.choice(['c', 'c d', '', chr(9)])}{i}" + r.choice(["\n", "\r\n"]) + "\n".join(s[a:a + w] for a in range(0, len(s), w)) + r.choice(["\n", "\n\n", ""])
    b = out.encode()
    return bytes(damage(r, b)) if r.random() < .5 else b


def arguments(r, files):
    number = lambda: r.choice(["0", "1", "2", "3", "7", "40", "-1", "x", "", "99999999999999999999", "1e3"]) if r.random() < .3 else str(r.randrange(4))
    pattern = lambda: dna(r, r.choice([0, 1, 5, 23, 64, 65, 200])) if r.random() < .3 else "".join(r.choices("ACGT", k=r.choice([4, 12, 23, 40, 64, 100])))
    f = lambda: r.choice(files + ["/nonexistent", "."]) if r.random() < .1 else r.choice(files)
    kind = r.randrange(12)
    if kind == 0: return ["info", f()], b""
    if kind == 1: return ["extract", f(), r.choice(["c0", "c1", "x"]), number(), number()], b""
    if kind == 2: return ["pack", *(["--index"] if r.random() < .5 else []), f(), "-o", files[0] + ".out"], b""
    if kind == 3: return ["shell", f()], "\n".join(f"{pattern()} {number()}" for _ in range(4)).encode() + bytes(r.randrange(256) for _ in range(9))
    a = ["search", "-k", number()]
    for o in ("--all", "--forward-only", "--count", "--iupac", "--align"):
        if r.random() < .3: a.append(o)
    if r.random() < .2: a += ["--threads", number()]
    for _ in range(r.randrange(1, 4)): a += ["-p", pattern()] if r.random() < .8 else ["-f", f()]
    a.append(f())
    if r.random() < .1: r.shuffle(a)
    return a, b""


def main():
    seconds, seed = float(sys.argv[1]), sys.argv[2] or str(random.SystemRandom().randrange(10 ** 9))
    r, end, runs, bad = random.Random(seed), time.time() + seconds, 0, 0
    env = dict(os.environ, UBSAN_OPTIONS="halt_on_error=1")
    print("seed", seed)
    with tempfile.TemporaryDirectory(prefix="minidna-fuzz-") as d:
        while time.time() < end and bad < 5:
            files = [f"{d}/{x}" for x in ("a.fa", "a.mdna", "b.mdna")]
            with open(files[0], "wb") as o: o.write(fasta(r))
            for x, opt in zip(files[1:], ([], ["--index"])):
                p = subprocess.run([BIN, "pack", *opt, files[0], "-o", x], capture_output=True, env=env)
                if p.returncode: open(x, "wb").write(b"MINIDNA\1")
            for x in files[1:]:
                if r.random() < .7:
                    b = damage(r, open(x, "rb").read())
                    with open(x, "wb") as o: o.write(sign(b) if r.random() < .5 else b)
            for _ in range(6):
                a, inp = arguments(r, files)
                runs += 1
                try:
                    p = subprocess.run([BIN, *a], input=inp, capture_output=True, timeout=30, env=env)
                    why = None
                    if p.returncode not in (0, 2) or b"Sanitizer" in p.stderr or b"runtime error" in p.stderr: why = p.stderr.decode(errors="replace")
                    elif p.returncode == 2 and (p.stdout or not p.stderr.startswith(b"error: ") or p.stderr.count(b"\n") != 1): why = f"bad error: {p.stdout[:200]} {p.stderr[:300]}"
                except subprocess.TimeoutExpired: why = "timeout"
                except ValueError: continue  # a zero byte in an argument
                if why:
                    bad += 1
                    keep = f"fuzz-crashes/{seed}-{runs}"
                    shutil.copytree(d, keep, dirs_exist_ok=True)
                    print("BAD", a, "files in", keep, "\n", why[:1500])
    print(runs, "runs,", bad, "bad")
    sys.exit(bad > 0)


main()
