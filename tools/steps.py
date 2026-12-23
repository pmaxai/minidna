#!/usr/bin/env python3
"""The least time of every step (MINIDNA_TRACE) over many runs, for one or more
binaries run alternately:
  tools/steps.py RUNS BINARY[,BINARY...] search -k 3 -f p.fa g.mdna"""
import os, re, subprocess, sys

runs, binaries, args = int(sys.argv[1]), sys.argv[2].split(","), sys.argv[3:]
least = [{} for _ in binaries]
for _ in range(runs):
    for b, table in zip(binaries, least):
        err = subprocess.run([b, *args], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, env=dict(os.environ, MINIDNA_TRACE="1")).stderr
        total = 0
        for line in err.splitlines():
            ms, what = re.match(r"\s*([\d.]+) ms  (.*)", line).groups()
            total += float(ms)
            table[what] = min(table.get(what, 1e9), float(ms))
        table["total"] = min(table.get("total", 1e9), total)
for b, table in zip(binaries, least):
    print(b)
    for what, ms in table.items():
        print(f"{ms:10.3f}  {what}")
