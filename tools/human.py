#!/usr/bin/env python3
"""Repeats a published CRISPR benchmark on the complete human genome (T2T-CHM13).

  python3 tools/human.py                  everything, in ~/minidna-human
  python3 tools/human.py --dry-run        only shows the plan and the checks
  python3 tools/human.py --threads 12 --memory 40 --minutes 180 --max-k 5 --normal-priority

The task: find every place where 61 guides, each with its NGG, occur with up to
k errors on both strands. The guides and the genome are those of the comparison
in the Sassy paper (Beeloo & Groot Koerkamp, 2026).

Careful with your computer: lowest priority for processor and disk (unless you ask
for the normal one), a limit on
memory and on time for every program, no root rights, nothing is installed, and
all files stay in one folder, which you can simply delete afterwards. Ctrl-C
stops it at any time; the next start goes on where it was."""
import argparse, gzip, hashlib, os, random, re, resource, shutil, signal, subprocess, sys, time, urllib.request
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GENOME = ("https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz", "md5", "06caded0055ec647a69acb708e13beff")
GUIDES = ("https://raw.githubusercontent.com/rickbeeloo/sassy-crispr-bench/f498a4d96a313dbbd832f1c46fa94939743adff6/data/curated_guides_with_PAM.txt", "sha256",
          "668173e54066c77da43a53e11c59f2c407c0620085619545cba112acaa97218c")
SASSY = ("https://conda.anaconda.org/bioconda/linux-64/sassy-0.2.2-h4349ce8_0.conda", "sha256", "a06623a37cd34a678506374230ef084c429ae59e33be2da6a32cc294d92ce858")
# the newest version is built from its source on crates.io, with a compiler that is only unpacked into the folder
NEW, CONDA = "0.3.1", "https://conda.anaconda.org/conda-forge/"
RUST = [(CONDA + "linux-64/rust-1.100.1-h7b7a376_0.conda", "sha256", "ae04fd1812ee0bfcfe70837dc31f15f658ccfdc8a134340c89873392b31c9379"),
        (CONDA + "noarch/rust-std-x86_64-unknown-linux-gnu-1.100.1-h480d76f_0.conda", "sha256", "f45db161af8ce8e7867e6a76a05f3da9dcde7e20a30825f7a2ea2b3c5a12e9f0")]
GB = 1 << 30
A = None

def say(s): print(s, flush=True)
def available():
    for l in open("/proc/meminfo"):
        if l.startswith("MemAvailable"): return int(l.split()[1]) * 1024
    return 0

def limits():
    """runs in every program we start, before it begins"""
    if not A.normal_priority: os.nice(19)
    resource.setrlimit(resource.RLIMIT_AS, (A.memory * GB, A.memory * GB)); resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    try: open("/proc/self/oom_score_adj", "w").write("1000")  # if memory runs out, the system ends this and not your work
    except OSError: pass
    os.setsid()

def run(cmd, out=None, runs=1, cwd=None):
    """best time and largest memory of some runs; None if it fails"""
    low, peak = None, 0
    if shutil.which("ionice") and not A.normal_priority: cmd = ["ionice", "-c3", *cmd]
    for _ in range(runs):
        if available() < 4 * GB: sys.exit("Less than 4 GB of memory are free now: stopping, so that your other tasks have enough.")
        with open(out or os.devnull, "wb") as o, open(A.dir + "/errors.txt", "wb") as e:
            t = time.monotonic(); p = subprocess.Popen(cmd, stdout=o, stderr=e, preexec_fn=limits, cwd=cwd)
            try:
                while True:
                    pid, status, use = os.wait4(p.pid, os.WNOHANG)
                    if pid: break
                    if time.monotonic() - t > A.minutes * 60: raise TimeoutError
                    time.sleep(.001 if time.monotonic() - t < 1 else .05)
            except BaseException as x:
                os.killpg(p.pid, signal.SIGKILL); os.wait4(p.pid, 0); p.returncode = -9
                if isinstance(x, TimeoutError): return None, 0, f"stopped after {A.minutes} minutes"
                raise
            t = time.monotonic() - t; p.returncode = os.waitstatus_to_exitcode(status)
        if p.returncode: return None, 0, open(A.dir + "/errors.txt", errors="replace").read().strip()[-300:] or f"exit code {p.returncode}"
        low, peak = min(t, low or t), max(peak, use.ru_maxrss * 1024)
        if t > 30: break
    return low, peak, ""

def get(source, path):
    url, kind, want = source
    if os.path.exists(path): return
    part = path + ".part"; have = os.path.getsize(part) if os.path.exists(part) else 0
    r = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
    try:
        with urllib.request.urlopen(r, timeout=60) as f:
            if have and f.status != 206: have = 0
            size, shown = have + int(f.headers.get("Content-Length") or 0), 0
            with open(part, "ab" if have else "wb") as o:
                while b := f.read(1 << 20):
                    o.write(b); have += len(b)
                    if size > 10 ** 8 and time.monotonic() - shown > 1: shown = time.monotonic(); print(f"\r  {have / 1e6:,.0f} of {size / 1e6:,.0f} MB", end="", flush=True)
            if size > 10 ** 8: print()
    except urllib.error.HTTPError as e:
        if e.code != 416: sys.exit(f"Could not download {url}: {e}")
    except OSError as e: sys.exit(f"\nThe download stopped ({e}). Start again to go on from here.")
    h = hashlib.new(kind)
    with open(part, "rb") as f:
        while b := f.read(1 << 22): h.update(b)
    if h.hexdigest() != want: os.remove(part); sys.exit(f"{url}: the checksum is wrong, so the file was deleted. Please start again.")
    os.rename(part, path)

def package(path):
    """the content of a .conda package as an open tar file"""
    lib = A.dir + "/python"
    if not os.path.exists(lib):
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "--disable-pip-version-check", "--break-system-packages", "--target", lib + ".tmp", "zstandard"], check=True); os.rename(lib + ".tmp", lib)
    if lib not in sys.path: sys.path.insert(0, lib)
    import io, tarfile, zipfile, zstandard
    with zipfile.ZipFile(path) as z: raw = z.read(next(n for n in z.namelist() if n.startswith("pkg-")))
    return tarfile.open(fileobj=zstandard.ZstdDecompressor().stream_reader(io.BytesIO(raw)), mode="r|")

def get_sassy():
    exe = A.dir + "/sassy"  # version 0.2.1
    if os.path.exists(exe): return exe
    say("Getting Sassy (the official Bioconda program) …"); get(SASSY, A.dir + "/sassy.conda")
    with package(A.dir + "/sassy.conda") as t:
        for m in t:
            if m.name == "bin/sassy":
                with open(exe + ".tmp", "wb") as o: shutil.copyfileobj(t.extractfile(m), o)
    os.chmod(exe + ".tmp", 0o755); os.rename(exe + ".tmp", exe); return exe

def get_new_sassy():
    """the newest version, built for this processor; None if that fails"""
    exe, rust, work = A.dir + "/sassy-" + NEW, A.dir + "/rust", A.dir + "/build"
    if os.path.exists(exe): return exe
    say(f"Getting Sassy {NEW}, the newest version: about 250 MB, then some minutes of building (only once) …")
    if not os.path.exists(rust):
        shutil.rmtree(rust + ".tmp", ignore_errors=True)
        for i, x in enumerate(RUST):
            f = f"{A.dir}/rust-{i}.conda"; get(x, f)
            with package(f) as t: t.extractall(rust + ".tmp", **({"filter": "tar"} if sys.version_info >= (3, 12) else {}))
            os.remove(f)
        os.rename(rust + ".tmp", rust)
    env = dict(os.environ, PATH=rust + "/bin:" + os.environ.get("PATH", ""), CARGO_HOME=work + "/home", RUSTFLAGS="-C target-cpu=native -C linker=gcc")
    for x in ("RUSTC", "RUSTC_WRAPPER", "RUSTUP_TOOLCHAIN", "CARGO_BUILD_TARGET"): env.pop(x, None)
    p = subprocess.run([rust + "/bin/cargo", "install", "-q", "sassy", "--version", NEW, "--locked", "--profile", "dist", "--jobs", str(A.threads), "--root", work + "/out", "--target-dir", work + "/target"],
                       env=env, cwd=A.dir, stderr=subprocess.PIPE, text=True, preexec_fn=None if A.normal_priority else lambda: os.nice(19) and None)
    if p.returncode:
        say("  This did not work, so only the older version will run. Please send these lines along:\n" + "\n".join("  " + x for x in p.stderr.strip().split("\n")[-15:])); return None
    os.rename(work + "/out/bin/sassy", exe); shutil.rmtree(work, ignore_errors=True); shutil.rmtree(rust, ignore_errors=True); return exe

def distance(a, b):
    d = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        p, d = d, [i]
        for j, y in enumerate(b, 1): d.append(min(p[j - 1] + (x != y), p[j] + 1, d[-1] + 1))
    return d[-1]
def rc(s): return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

def check(guides, sassy, mine, k, packed):
    """every place of Sassy must be in minidna's list with no more errors, and a sample
    of minidna's places with an exact NGG must be near one of Sassy's"""
    places, near = {}, {}
    for l in open(sassy):
        x = l.rstrip("\n").split("\t")
        if x[0] == "guide" or len(x) < 6: continue
        rec = x[1].split()[0]; places[x[0], rec, int(x[5]), x[3]] = int(x[2]); near.setdefault((x[0], rec, x[3]), set()).add(int(x[5]) // 64)
    total, lines, r, sample = len(places), 0, random.Random(k), []
    for l in open(mine):
        g, rec, s, e, d, c = l.rstrip("\n").split("\t"); g = guides[int(g[1:])]; lines += 1
        if places and places.get((g, rec, int(e), d), -1) >= int(c): del places[g, rec, int(e), d]
        if len(sample) < 1500: sample.append((g, rec, int(s), int(e), d))
        elif (i := r.randrange(lines)) < 1500: sample[i] = (g, rec, int(s), int(e), d)
    alone = tested = 0
    for g, rec, s, e, d in sample:
        t = subprocess.run([ROOT + "/minidna", "extract", packed, rec, str(s), str(e)], capture_output=True, text=True).stdout.strip()
        if d == "-": t = rc(t)
        if not t.endswith("GG") or len(t) < 4 or distance(g[:-3], t[:-3]) > k: continue
        tested += 1; alone += not any(b in near.get((g, rec, d), ()) for b in ((e - 30) // 64, e // 64, (e + 30) // 64))
    return total, len(places), lines, tested, alone

def sec(t): return "failed" if t is None else f"{t * 1000:.0f} ms" if t < 1 else f"{t:.1f} s"
def main():
    global A
    cores = os.cpu_count() or 1
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="~/minidna-human", help="folder for all files (default ~/minidna-human)")
    ap.add_argument("--threads", type=int, default=max(1, min(4, cores // 2)), help="default: 4, or half of the processor's threads if that is less")
    ap.add_argument("--memory", type=int, default=16, metavar="GB", help="limit for every program (default 16)")
    ap.add_argument("--minutes", type=int, default=30, help="limit for every single run (default 30)")
    ap.add_argument("--max-k", type=int, default=4, help="try 0 to this many errors (default 4; 5 makes big lists)")
    ap.add_argument("--genome", metavar="FILE.fa", help="another genome instead of the human one"); ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--normal-priority", action="store_true", help="compete with other programs as usual: steadier times")
    A = ap.parse_args(); A.dir = os.path.abspath(os.path.expanduser(A.dir)); fa = os.path.abspath(A.genome) if A.genome else A.dir + "/chm13v2.0.fa"
    top = A.dir
    while not os.path.exists(top): top = os.path.dirname(top)
    disk, need = shutil.disk_usage(top).free, 4 if os.path.exists(A.dir + "/index.mdna") else 20
    say(f"Folder: {A.dir} ({disk / GB:.0f} GB free, up to {need} needed)\nMemory: {available() / GB:.0f} GB free, at most {A.memory} GB for a program\n"
        f"Processor: {A.threads} of {cores} threads, {'normal' if A.normal_priority else 'lowest'} priority; load now {os.getloadavg()[0]:.1f}")
    if disk < need * GB: sys.exit("Not enough disk space; choose another folder with --dir.")
    if available() < min(A.memory, 10) * GB: sys.exit("Not enough free memory right now (10 GB are needed); try again later.")
    if A.dry_run: return say("Everything is ready. This was only a check: nothing was downloaded or started.")
    os.makedirs(A.dir, exist_ok=True)
    say("Building minidna …"); subprocess.run(["./build.sh"], cwd=ROOT, check=True, stdout=subprocess.DEVNULL, preexec_fn=lambda: None if A.normal_priority else os.nice(19) and None); mini = ROOT + "/minidna"
    get(GUIDES, A.dir + "/guides.txt"); sassy = get_sassy(); newest = get_new_sassy()
    guides = open(A.dir + "/guides.txt").read().split()
    with open(A.dir + "/guides.fa", "w") as o: o.write("".join(f">g{i}\n{g}\n" for i, g in enumerate(guides)))
    if not A.normal_priority: os.nice(10)
    if not os.path.exists(fa):
        say("Getting the human genome (about 1 GB, only once) …"); get(GENOME, fa + ".gz"); say("Unpacking it …")
        with gzip.open(fa + ".gz") as f, open(fa + ".tmp", "wb") as o: shutil.copyfileobj(f, o, 1 << 22)
        os.rename(fa + ".tmp", fa); os.remove(fa + ".gz")
    files = {n: f"{A.dir}/{n}.mdna" for n in ("packed", "index")}; stamp = f"{fa} {os.path.getsize(fa)}"
    try: same = open(A.dir + "/packed-from.txt").read() == stamp
    except OSError: same = False
    for n, f in files.items():
        if os.path.exists(f) and same and run([mini, "info", f])[0] is not None: continue
        t, peak, err = run([mini, "pack", *(["--index"] if n == "index" else []), fa, "-o", f + ".tmp"])
        if t is None: sys.exit("Packing failed: " + err)
        os.rename(f + ".tmp", f); say(f"Made the {n} file in {sec(t)}: {os.path.getsize(f) / 1e9:.1f} GB, with {peak / 1e9:.1f} GB of memory")
    open(A.dir + "/packed-from.txt", "w").write(stamp)
    cpu = next((l.split(":")[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")), "?")
    say(f"\n61 guides, both strands, {A.threads} threads, {cpu}\nTimes are from start to end, with reading the genome and writing the list.\n")
    head = f"{'errors':>6} |{'minidna':>9}{'packed':>9}{'index':>9} |{'S. 0.2.1':>9}{'S. ' + NEW:>9}{'S. crispr':>10} | {'same file':14}{'packed':14}{'index':14}| {'places':>10}  check"
    say(head + "\n" + "-" * len(head)); most = {}; bad = False
    for k in range(A.max_k + 1):
        m, s, notes = A.dir + "/minidna.tsv", A.dir + "/sassy.tsv", []
        def go(name, *a, **kw):
            t, p, err = run(*a, **kw); most[name] = max(most.get(name, 0), p)
            if err: notes.append(f"{name}: {err}")
            return t
        t = [go("minidna", [mini, "search", "--iupac", "--all", "-k", str(k), "--threads", str(A.threads), "-f", A.dir + "/guides.fa", f], out=m, runs=3) for f in (fa, *files.values())]
        def search(exe): return go("Sassy", [exe, "search", "--pattern-fasta", A.dir + "/guides.fa", "-k", str(k), "--max-n-frac", "0", "--v2", "-j", str(A.threads), fa], out=s, runs=2)
        def crispr(exe, *more): return go("Sassy crispr", [exe, "crispr", "-g", A.dir + "/guides.txt", "-k", str(k), "--max-n-frac", "0", *more, "-j", str(A.threads), fa], out=s, runs=2)
        old, new = search(sassy), search(newest) if newest else None
        cr = min((x for x in ([crispr(newest, "--v2"), crispr(newest)] if newest else [crispr(sassy)]) if x is not None), default=None)
        rival = min((x for x in (old, new, cr) if x is not None), default=None)
        def versus(x):
            if x is None or rival is None: return "-"
            q = rival / x; return "about the same" if 1 / 1.1 < q < 1.1 else f"{q:.{0 if q >= 10 else 1}f}x faster" if q > 1 else f"{1 / q:.1f}x SLOWER"
        places = 0
        if t[2] is not None and cr is not None:
            total, missing, places, tested, alone = check(guides, s, m, k, files["packed"]); bad |= missing > 0
            word = "ok" if not missing else f"{missing} PLACES MISSING"
            word += f" ({total:,} of Sassy found" + (f"; {alone} of {tested} tested extra" if alone else "") + ")"
        else: word = "not checked"; bad = True
        say(f"{k:6} |{sec(t[0]):>9}{sec(t[1]):>9}{sec(t[2]):>9} |{sec(old):>9}{sec(new) if newest else "-":>9}{sec(cr):>10} | " + "".join(f"{versus(x):14}" for x in t) + f"| {places:10,}  {word}")
        for x in notes: say("       " + x)
        for f in (m, s):
            if os.path.exists(f): os.remove(f)
    say("\nminidna: from the same FASTA file as Sassy; packed and index: from its own files, made once."
        f"\nS. 0.2.1, S. {NEW}: two versions of Sassy in the mode for many patterns, the same task as minidna's."
        "\nS. crispr: the CRISPR mode of the newest one, which needs an exact NGG; the better of its two methods."
        "\nfaster / SLOWER: against the fastest of the three."
        "\nplaces: every end position, so one place in the genome can count several times."
        "\nLargest memory: " + ", ".join(f"{n} {p / 1e9:.1f} GB" for n, p in most.items()) + f"; load at the end {os.getloadavg()[0]:.1f}"
        f"\nTo remove everything: rm -r {A.dir}")
    sys.exit(bad)
if __name__ == "__main__":
    try: main()
    except KeyboardInterrupt: sys.exit("\nStopped. Start again to go on.")
