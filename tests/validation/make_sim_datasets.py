#!/usr/bin/env python3
"""Synthetic inputs for the simulation differential (run_sim_grid.sh, run_datasets.sh).

Usage: make_sim_datasets.py OUTDIR QUALITY_REF_75BP [YEAST_FASTA_GZ]

Everything is generated from a fixed seed, so the files are the same on every run
and every platform. Nothing large is committed.

Transcriptomes
  synth_iupac.fa   1500 transcripts, 20 to 8000 bp. Half are clean ACGT. The rest
                   carry what the read generator must skip or translate exactly as
                   Rsubread does: scattered IUPAC codes, N runs, lowercase segments,
                   U instead of T, and a few transcripts that are all N.
  synth_short.fa   1200 transcripts of 1 to 700 bp, plus the boundary lengths
                   74/75/76 and 499/500/501. With the default fragment lengths
                   (75 to 500) most of them go through .simFragments()'s redraw of
                   fragments longer than the transcript, and those shorter than
                   fragment.length.min get no reads.
  yeast_iupac.fa   (only with YEAST_FASTA_GZ) the yeast cDNA with the same
                   injections, for runs at 10^6 reads.

Expression tables for the synthetic transcriptomes (TranscriptID<TAB>level)
  iupac_lognormal.tsv  log-normal levels with zeros and NA
  iupac_skew.tsv       a power law: the top transcript takes about a fifth of
                       the library
  iupac_sparse.tsv     12 expressed transcripts, all others 0
  short_all1.tsv       every transcript at level 1

Quality references, derived from Rsubread's 75 bp reference
  q75_binned.txt   NovaSeq-style four-value binning (Phred 2, 12, 23, 37)
  q75_lowq.txt     half the bases replaced by Phred 0 to 10
  q75_q0.txt       every base Phred 0 ('!')
  q75_phred64.txt  Phred+64 offset (bytes up to 0x69)
  q75_crlf.txt     CRLF line ends (strings become 76 bytes: an error in Rsubread)
  q75_mixed.txt    every 50th string one byte short (an error in Rsubread)
"""
import gzip
import math
import os
import sys

import random

out = sys.argv[1]
qref = sys.argv[2]
yeast = sys.argv[3] if len(sys.argv) > 3 else None
os.makedirs(out, exist_ok=True)
rng = random.Random(20261203)

IUPAC = "RYKMSWBDHVN"


def clean(n):
    return [rng.choice("ACGT") for _ in range(n)]


def inject(seq, style):
    """Apply one injection style to a list of bases (in place) and return it."""
    n = len(seq)
    if style == "iupac":
        for i in range(n):
            if rng.random() < 0.03:
                seq[i] = rng.choice(IUPAC)
    elif style == "nrun":
        for _ in range(rng.randint(1, 3)):
            a = rng.randrange(n)
            for i in range(a, min(n, a + rng.randint(1, 80))):
                seq[i] = "N"
    elif style == "lower":
        a = rng.randrange(n)
        b = n if rng.random() < 0.3 else min(n, a + rng.randint(1, 400))
        for i in range(0 if b == n and rng.random() < 0.5 else a, b):
            seq[i] = seq[i].lower()
    elif style == "rna":
        for i in range(n):
            if seq[i] == "T":
                seq[i] = "U"
    elif style == "alln":
        seq[:] = ["N"] * n
    elif style == "mixed":
        for s in ("iupac", "nrun", "lower"):
            inject(seq, s)
    return seq


def pick_style():
    r = rng.random()
    for style, p in (("clean", 0.50), ("iupac", 0.15), ("nrun", 0.12), ("lower", 0.10),
                     ("rna", 0.05), ("mixed", 0.06), ("alln", 0.02)):
        if r < p:
            return style
        r -= p
    return "clean"


def write_fasta(path, records):
    with open(path, "w", newline="\n") as f:
        for name, seq in records:
            f.write(f">{name}\n")
            width = rng.choice((60, 70, 80))
            s = "".join(seq)
            for k in range(0, len(s), width):
                f.write(s[k:k + width] + "\n")


def write_tsv(path, rows):
    with open(path, "w", newline="\n") as f:
        for name, v in rows:
            f.write(f"{name}\t{v}\n")


# --- synth_iupac.fa and its expression tables
iupac = []
for i in range(1500):
    L = max(20, min(8000, int(math.exp(rng.gauss(6.6, 1.0)))))
    style = pick_style()
    if style == "alln":
        L = min(L, 600)
    iupac.append((f"s{i:04d}", inject(clean(L), style)))
write_fasta(os.path.join(out, "synth_iupac.fa"), iupac)
names = [n for n, _ in iupac]


def lognormal_level():
    r = rng.random()
    if r < 0.2:
        return "0"
    if r < 0.23:
        return "NA"
    # 10 digits: lognormvariate goes through libm exp/log, whose last bit differs between
    # platforms; a 1-ulp difference must not reach the text
    return format(rng.lognormvariate(0, 1.5), ".10g")


write_tsv(os.path.join(out, "iupac_lognormal.tsv"), [(n, lognormal_level()) for n in names])
ranks = list(range(1, len(names) + 1))
rng.shuffle(ranks)
write_tsv(os.path.join(out, "iupac_skew.tsv"), [(n, format(1e6 / r ** 1.3, ".10g")) for n, r in zip(names, ranks)])
on = set(rng.sample(range(len(names)), 12))
write_tsv(os.path.join(out, "iupac_sparse.tsv"),
          [(n, repr(rng.uniform(0.5, 50)) if i in on else "0") for i, n in enumerate(names)])

# --- synth_short.fa
lengths = [rng.randint(1, 700) for _ in range(1200)] + [74, 75, 76, 499, 500, 501]
rng.shuffle(lengths)
short = [(f"t{i:04d}", clean(L)) for i, L in enumerate(lengths)]
write_fasta(os.path.join(out, "synth_short.fa"), short)
write_tsv(os.path.join(out, "short_all1.tsv"), [(n, "1") for n, _ in short])

# --- quality references
with open(qref, "rb") as f:
    q = [l.rstrip(b"\n") for l in f]
assert all(len(l) == 75 for l in q), "expected a 75 bp quality reference"


def binq(c):
    p = c - 33
    return 33 + (2 if p < 3 else 12 if p < 15 else 23 if p < 30 else 37)


def wq(name, lines, end=b"\n"):
    with open(os.path.join(out, name), "wb") as f:
        for l in lines:
            f.write(l + end)


wq("q75_binned.txt", [bytes(binq(c) for c in l) for l in q[:5000]])
wq("q75_lowq.txt", [bytes(33 + rng.randint(0, 10) if rng.random() < 0.5 else c for c in l) for l in q[:5000]])
wq("q75_q0.txt", [b"!" * 75] * 200)
wq("q75_phred64.txt", [bytes(c + 31 for c in l) for l in q[:5000]])
wq("q75_crlf.txt", q[:2000], b"\r\n")
wq("q75_mixed.txt", [l[:74] if i % 50 == 49 else l for i, l in enumerate(q[:2000])])

# --- yeast with injections (sequence lines only; headers unchanged)
if yeast:
    with gzip.open(yeast, "rt", newline="\n") as f, open(os.path.join(out, "yeast_iupac.fa"), "w", newline="\n") as o:
        style = "clean"
        for line in f:
            if line.startswith(">"):
                style = pick_style()
                if style == "alln":
                    style = "nrun"
                o.write(line)
            else:
                s = list(line.rstrip("\n"))
                if s and style != "clean":
                    inject(s, style if style != "nrun" or rng.random() < 0.2 else "clean")
                o.write("".join(s) + "\n")
