#!/usr/bin/env python3
"""End-to-end fuzzer: random small FASTA files, expression tables, quality references and
arguments, each run through diff_sim.sh (simreads vs Rsubread::simReads()).

Usage: python3 -I tests/validation/fuzz_sim.py OUTDIR [N=500] [SEED=20261204] [JOBS=6]

A case passes if the outputs are identical, or if both sides fail for one of the
reasons in BOTH_FAIL (R's message and simreads' message). The inputs of every case are
kept in OUTDIR/inputs and its arguments in OUTDIR/cases.tsv, so a failure can be rerun
with diff_sim.sh alone. The same SEED gives the same cases.
"""
import concurrent.futures
import gzip
import os
import random
import re
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.abspath(sys.argv[1])
N = int(sys.argv[2]) if len(sys.argv) > 2 else 500
SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 20261204
JOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 6
inp = os.path.join(out, "inputs")
os.makedirs(inp, exist_ok=True)

# Both sides fail, for the same reason (R's log, simreads' stderr).
BOTH_FAIL = [
    (r"NA in probability vector", r"NA in probability vector"),
    (r"no positive probabilities", r"no positive probabilities"),
    (r"expression levels are all zero", r"expression levels are all zero"),
    (r"quality strings must be [0-9]+-byte long", r"quality strings must be [0-9]+-byte long"),
    (r"line width of the fasta file excessed", r"line width of the fasta file excessed"),
    (r"NAs in foreign function call \(arg 6\)", r"NAs in foreign function call \(arg 6\)"),
]

IUPAC = "ACGTACGTACGTNRYKMSWBDHVUacgtn*-."


def make_case(k):
    rng = random.Random(SEED * 1000003 + k)
    c = {"seed": rng.randint(-2147483647, 2147483647)}
    pe = rng.random() < 0.5
    ss = rng.choice([0, 0, 1, 2])
    simplify = rng.random() < 0.4
    # read length, quality reference, fragment lengths
    rl = rng.choice([75, 75, 100, rng.randint(1, 250)])
    err = rng.random() < 0.7
    qref = ""
    if err and rl not in (75, 100) or err and rng.random() < 0.15:
        q = os.path.join(inp, f"c{k}.q.txt")
        n_q = rng.choice([1, 2, 5, 100, 1000])
        with open(q, "wb") as f:
            for _ in range(n_q):
                f.write(bytes(rng.randint(33, 74) for _ in range(rl)) + b"\n")
        qref = q
    lo = rl + rng.choice([0, 0, 1, 10, 100, 300])
    hi = lo + rng.choice([0, 1, 50, 425, 425, 2000])
    mean = rng.choice([180, (lo + hi) / 2, rng.uniform(1, 2 * hi), lo, hi])
    sd = rng.choice([40, mean / 4, mean / 2, rng.uniform(max(1, mean / 8), 3 * mean + 10)])
    lib = rng.choice([1, 10, 100, 1000, 5000, 20000])
    # transcripts
    n_tx = rng.choice([1, 2, 3, 5, 10, 30])
    width = rng.choice([60, 70, 80, 1, 2, rng.randint(1, 997)])
    var_width = rng.random() < 0.1
    gz = rng.random() < 0.2
    # blank lines in gzip input make Rsubread merge lines (emulated, see run_compat.sh),
    # which changes the names this generator writes to the expression table
    blank_p = 0 if gz else rng.choice([0, 0, 0, 0.05])
    crlf = simplify and rng.random() < 0.1
    alphabet = IUPAC if rng.random() < 0.25 else "ACGT"
    seqs, names = [], []
    for i in range(n_tx):
        L = rng.choice([1, 2, rng.randint(3, 80), rl, lo, hi, rng.randint(50, 3000), rng.randint(50, 3000)])
        if seqs and rng.random() < 0.05:
            s = rng.choice(seqs)  # a duplicate sequence
        else:
            s = "".join(rng.choice(alphabet) for _ in range(L))
        seqs.append(s)
        n = rng.choice([f"t{i}", f"tx_{i}.1", f"ENST{i:011d}.2", f"t{i}-x"])
        if i == 1 and rng.random() < 0.1:
            n = rng.choice(["NA", "tx\xe9", "　", "1.5"]) if not simplify else n
        if simplify:
            n += rng.choice(["|g|x", " desc", "|", " a|b"])
        names.append(n)
    eol = "\r\n" if crlf else "\n"
    text = []
    for n, s in zip(names, seqs):
        text.append(">" + n)
        p = 0
        while p < len(s):
            w = rng.randint(1, 997) if var_width else width
            text.append(s[p:p + w])
            p += w
            if blank_p and rng.random() < blank_p:
                text.append("")
    data = (eol.join(text) + eol).encode("utf-8" if not any("\xe9" in n for n in names) else "latin-1")
    fa = os.path.join(inp, f"c{k}.fa")
    if gz:
        fa += ".gz"
        with gzip.open(fa, "wb", compresslevel=rng.choice([1, 6, 9])) as f:
            f.write(data)
    else:
        with open(fa, "wb") as f:
            f.write(data)
    # expression levels, by the names simReads() sees
    enc = "latin-1" if any("\xe9" in n for n in names) else "utf-8"
    vals = [rng.choice(["1", "2", "0", "NA", f"{rng.lognormvariate(0, 2):.17g}", f"{rng.lognormvariate(0, 2):.17g}",
                        f"{rng.uniform(0, 5):.6f}"]) for _ in names]
    if all(v in ("0", "NA") for v in vals) and rng.random() < 0.9:
        vals[rng.randrange(len(vals))] = "1"
    lines = []
    for n, v in zip(names, vals):
        if simplify:
            n = re.split(r"[| ]", n)[0]
        lines.append(n.encode(enc) + b"\t" + v.encode() + b"\n")
    rng.shuffle(lines)
    ex = os.path.join(inp, f"c{k}.tsv")
    with open(ex, "wb") as f:
        f.writelines(lines)
    c.update(fasta=fa, expr=ex, lib=lib, rl=rl, truth=int(rng.random() < 0.5), err=int(err), qref=qref,
             pe=int(pe), min=lo, max=hi, mean=f"{mean:.17g}", sd=f"{sd:.17g}", simplify=int(simplify), ss=ss)
    return c


def run(k):
    c = make_case(k)
    args = [os.path.join(here, "diff_sim.sh"), os.path.join(out, "sim"), f"c{k}"] + [f"{a}={v}" for a, v in c.items()]
    r = subprocess.run(args, capture_output=True, text=True, errors="replace")
    line = (r.stdout.strip().splitlines() or ["(no output) " + r.stderr[-300:]])[-1]
    if r.returncode == 0:
        return k, c, "PASS", line
    if "both error, but the case names no expected error" in line:
        rlog = open(os.path.join(out, "sim", f"c{k}.ref.log"), errors="replace").read()
        slog = open(os.path.join(out, "sim", f"c{k}.rs.log"), errors="replace").read()
        for rre, sre in BOTH_FAIL:
            if re.search(rre, rlog) and re.search(sre, slog):
                return k, c, "PASS", f"PASS  c{k}  (both error: /{rre}/)"
    return k, c, "FAIL", line


# R/Rsubread preflight once; diff_sim.sh then skips it (its parent is this process)
pf = subprocess.run(["bash", "-c", f'here="{here}"; . "{here}/preflight.sh"'])
if pf.returncode != 0:
    sys.exit(2)
os.environ["SIMREADS_PREFLIGHT_TOKEN"] = str(os.getpid())
res = {}
with concurrent.futures.ThreadPoolExecutor(JOBS) as ex:
    for k, c, st, line in ex.map(run, range(N)):
        res[k] = (c, st, line)
        print(line, flush=True)
with open(os.path.join(out, "cases.tsv"), "w") as f:
    keys = list(res[0][0].keys())
    f.write("case\tstatus\t" + "\t".join(keys) + "\n")
    for k in sorted(res):
        c, st, _ = res[k]
        f.write(f"c{k}\t{st}\t" + "\t".join(str(c[x]) for x in keys) + "\n")
n_fail = sum(1 for c, st, _ in res.values() if st == "FAIL")
n_both = sum(1 for c, st, line in res.values() if "both error" in line)
print(f"fuzz_sim: seed {SEED}, {N} cases, {N - n_fail} passed ({n_both} where both fail), {n_fail} failed")
sys.exit(1 if n_fail else 0)
