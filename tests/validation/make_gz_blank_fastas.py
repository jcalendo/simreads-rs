#!/usr/bin/env python3
"""Gzipped FASTA files with empty lines, to test the emulation of Rsubread's gzip line reader.

Usage: make_gz_blank_fastas.py OUTDIR

Rsubread's `seekgz_gets` can merge several lines into one when it reads an
empty line. Whether that happens depends on where the deflate blocks fall
(docs/FIDELITY.md section 3). These files vary the file size, the number and
position of empty lines, and the compressor (gzip -1/-6/-9, pigz, bgzip,
Python zlib with full flushes, multi-member concatenation), so that empty
lines land at many positions relative to block and segment boundaries.
"""
import os
import random
import subprocess
import sys
import zlib

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(20261202)


def fasta(n_tx, blank_p, width, minlen, maxlen):
    lines = []
    for i in range(n_tx):
        lines.append(f">t{i} desc|{i}")
        L = rng.randint(minlen, maxlen)
        s = "".join(rng.choice("ACGT") for _ in range(L))
        for k in range(0, L, width):
            lines.append(s[k:k + width])
            if rng.random() < blank_p:
                lines.append("")
    if rng.random() < 0.5:
        lines.insert(rng.randint(1, len(lines)), "")
    return ("\n".join(lines) + "\n").encode()


def zlib_gzip(data, level, flush_every):
    """A gzip member whose deflate stream has extra block boundaries (Z_FULL_FLUSH)."""
    c = zlib.compressobj(level, zlib.DEFLATED, 31)
    parts = []
    for k in range(0, len(data), flush_every):
        parts.append(c.compress(data[k:k + flush_every]))
        parts.append(c.flush(zlib.Z_FULL_FLUSH))
    parts.append(c.flush())
    return b"".join(parts)


def run(cmd, data):
    return subprocess.run(cmd, input=data, stdout=subprocess.PIPE, check=True).stdout


n = 0
for size in [(3, 0.3, 60, 20, 200), (40, 0.05, 60, 200, 2000), (200, 0.01, 70, 300, 3000),
             (800, 0.002, 60, 300, 5000), (30, 0.4, 10, 50, 400)]:
    for rep in range(3):
        data = fasta(*size)
        variants = {
            "g1": run(["gzip", "-1", "-c", "-n"], data),
            "g6": run(["gzip", "-6", "-c", "-n"], data),
            "g9": run(["gzip", "-9", "-c", "-n"], data),
            "pigz": run(["pigz", "-c", "-n", "-b", "32"], data),
            "bgzf": run(["bgzip", "-c"], data),
            "zf997": zlib_gzip(data, 6, 997),
            "zf4096": zlib_gzip(data, 9, 4096),
        }
        cut = rng.randint(1, len(data) - 1)
        variants["multi"] = run(["gzip", "-c", "-n"], data[:cut]) + run(["gzip", "-c", "-n"], data[cut:])
        for tag, gz in variants.items():
            with open(os.path.join(out, f"blank{n:02d}_{tag}.fa.gz"), "wb") as f:
                f.write(gz)
        n += 1
print(f"wrote {n * 8} files to {out}")
