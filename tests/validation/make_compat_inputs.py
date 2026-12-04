#!/usr/bin/env python3
"""Inputs for run_compat.sh: FASTA, expression and quality files at the edges of what
Rsubread's simReads() accepts. Deterministic (fixed seed).

Usage: make_compat_inputs.py OUTDIR

Writes, for each case NAME, NAME.fa and NAME.tsv (the expression table, names as
simReads() sees them: with --simplify-transcript-names where the case name starts with
"s_"), and quality files q_*.txt. See run_compat.sh for what each one tests.
"""
import os
import random
import struct
import sys
import zlib

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(20261204)


def seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n)).encode()


def write_fasta(name, records, width=60, eol=b"\n", levels=None, simplify=False):
    """records: list of (header bytes without '>', sequence bytes)."""
    with open(os.path.join(out, name + ".fa"), "wb") as f:
        for h, s in records:
            f.write(b">" + h + eol)
            for k in range(0, len(s), width):
                f.write(s[k:k + width] + eol)
    with open(os.path.join(out, name + ".tsv"), "wb") as f:
        for i, (h, s) in enumerate(records):
            n = h + (eol[:-1] if not simplify else b"")
            if simplify:
                for c in (b"|", b" "):
                    n = n.split(c)[0]
            v = levels[i] if levels else rng.choice([b"1", b"2.5", b"0.75", b"4", b"0", b"10"])
            f.write(n + b"\t" + v + b"\n")


def names_case(name, names, lens=None):
    lens = lens or [rng.randint(400, 900) for _ in names]
    levels = [b"1"] * len(names)
    write_fasta(name, [(n, seq(L)) for n, L in zip(names, lens)], levels=levels)


# A. CRLF line endings: names keep the \r (refused, R crashes); with simplify the name
# is cut at the first '|' or space, before the \r, and sequences keep their \r
# (it counts towards the length and is reverse-complemented to N).
crlf = [(b"tx%d|gene%d desc" % (i, i), seq(rng.randint(300, 1500))) for i in range(8)]
write_fasta("s_crlf", crlf, eol=b"\r\n", simplify=True)
write_fasta("crlf", crlf, eol=b"\r\n")

# B. Transcript names.
names_case("n_na_mid", [b"tx1", b"NA", b"tx3"])
names_case("n_na_first", [b"NA", b"tx2", b"tx3"])
names_case("n_tf", [b"T", b"F"])
names_case("n_int", [b"1", b"2", b"3"])
names_case("n_dbl_then_text", [b"1.5", b"tx2", b"3"])
names_case("n_lead_space", [b" lead", b"tx2", b"trail "])
names_case("n_utf8", ["txé".encode(), "中文".encode(), b"tx3", "\U0001F600".encode()])
names_case("n_long", [b"L" * 996, b"tx2"])
names_case("n_special", [b"a#b", b"it's", b"back\\slash", b"50%", b"a,b", b"x=y", b"(p)", b"$HOME"])
names_case("n_nbsp_only", [b"tx1", " ".encode()])
names_case("n_ideo_space_only", [b"tx1", "\u3000".encode()])
names_case("n_ideo_space_first", ["\u3000".encode(), b"tx2"])
names_case("n_latin1_second", [b"tx1", b"tx\xe9"])
names_case("n_latin1_first", [b"\xe9tx", b"tx1"])
names_case("n_int_latin1", [b"1", b"\xe9"])
names_case("n_quote", [b'tx"1', b"tx2"])
names_case("n_tab", [b"tx\t1", b"tx2"])
names_case("n_hash_first", [b"#tx", b"tx2"])
# a header line '>' alone followed by another header: one transcript named "\n>b"
with open(os.path.join(out, "n_newline.fa"), "wb") as f:
    f.write(b">\n>b\n" + seq(500) + b"\n")
with open(os.path.join(out, "n_newline.tsv"), "wb") as f:
    f.write(b">b\t1\n")

# C. Fragment lengths: transcripts from 40 to 6000 bp.
frag_lens = [40, 74, 75, 76, 120, 180, 250, 400, 700, 1000, 1500, 2500, 4000, 6000]
write_fasta("frag", [(b"f%d_%d" % (i, L), seq(L)) for i, L in enumerate(frag_lens)],
            levels=[b"%g" % rng.choice([0.5, 1, 2, 5]) for _ in frag_lens])

# D. Short transcripts (shorter than, equal to, just over the read length).
short_lens = [1, 2, 10, 74, 75, 76, 99, 100, 101, 150, 151, 500]
write_fasta("short", [(b"s%d" % L, seq(L)) for L in short_lens], levels=[b"1"] * len(short_lens))

# F. A shuffled expression table (lines in another order than the FASTA).
write_fasta("shuf", [(b"t%d desc" % i, seq(rng.randint(200, 2000))) for i in range(30)])
with open(os.path.join(out, "shuf.tsv"), "rb") as f:
    lines = f.read().splitlines(keepends=True)
rng.shuffle(lines)
with open(os.path.join(out, "shuf_shuffled.tsv"), "wb") as f:
    f.writelines(lines)


# H. Error order: a FASTA with a duplicate name, levels that are all zero or negative, a
# FASTA with replicate sequences (Rsubread's warning comes before quality-file errors).
dup = seq(700)
with open(os.path.join(out, "dupname.fa"), "wb") as f:
    f.write(b">a\n" + seq(500) + b"\n>b\n" + seq(600) + b"\n>a\n" + seq(400) + b"\n")
with open(os.path.join(out, "dupname.tsv"), "wb") as f:
    f.write(b"a\t1\nb\t2\n")
write_fasta("dupseq", [(b"d1", dup), (b"d2", dup), (b"d3", seq(900)), (b"d4", dup)], levels=[b"1", b"2", b"1", b"0"])
with open(os.path.join(out, "frag_zero.tsv"), "wb") as f:
    f.write(b"".join(b"f%d_%d\t0\n" % (i, L) for i, L in enumerate(frag_lens)))
with open(os.path.join(out, "frag_neg.tsv"), "wb") as f:
    f.write(b"".join(b"f%d_%d\t%s\n" % (i, L, b"-1" if i == 3 else b"1") for i, L in enumerate(frag_lens)))
names_case("n_latin1_long", [b"\xe9abcdefghij\xe4\xb8\xadxyz", b"tx1"])
names_case("n_bom", [b"\xef\xbb\xbftx1", b"tx2", b"tx3"])
names_case("n_latin1_budget", [b"\xe9abc\xf0\x9f\x98\x80x\xc2", b"tx1"])

# E. Quality references. Rsubread reads them with autozip_gets(fp, buf, 250); a plain
# file's first call can return 2 more bytes (the first_chars sniff), so a first line of
# read.length + 2 bytes behaves differently from the rest.
def qline(n, alphabet=None):
    alphabet = alphabet or [chr(c) for c in range(35, 75)]
    return "".join(rng.choice(alphabet) for _ in range(n)).encode()


def qfile(name, data):
    with open(os.path.join(out, "q_" + name + ".txt"), "wb") as f:
        f.write(data)


qfile("rl1_one", b"I\n")
qfile("rl1_many", b"".join(qline(1) + b"\n" for _ in range(500)))
qfile("rl2_many", b"".join(qline(2) + b"\n" for _ in range(500)))
qfile("rl75_one", qline(75) + b"\n")
qfile("rl75_onebyte", b"I")
qfile("rl75_bom", b"\xef\xbb\xbf" + b"".join(qline(75) + b"\n" for _ in range(300)))
qfile("rl75_lowbytes", b"".join(qline(75, [chr(c) for c in range(1, 33) if c != 10]) + b"\n" for _ in range(300)))
qfile("rl75_highbytes", b"".join(qline(75, [chr(c) for c in range(0x6a, 0x80)]) + b"\n" for _ in range(300)))
qfile("rl75_8bit", b"".join(bytes(rng.randrange(0x80, 0x100) for _ in range(75)) + b"\n" for _ in range(300)))
qfile("rl75_mixed", b"".join(qline(75, [chr(c) for c in range(33, 127)]) + b"\n" for _ in range(2000)))
qfile("rl74_first77", qline(76) + b"\n" + b"".join(qline(74) + b"\n" for _ in range(100)))
qfile("rl249_one", qline(249) + b"\n")
qfile("rl249_many", b"".join(qline(249) + b"\n" for _ in range(200)))
qfile("rl250_one", qline(250) + b"\n")
qfile("rl100_crlf", b"".join(qline(100) + b"\r\n" for _ in range(200)))


# G. Gzip containers that are valid but unusual, and two that are broken.
gz_records = [(b"g%d" % i, seq(rng.randint(100, 3000))) for i in range(20)]
write_fasta("gz", gz_records, width=70, levels=[b"1"] * 20)
plain = open(os.path.join(out, "gz.fa"), "rb").read()


def member(data, level=6, flush_every=0, mode=zlib.Z_SYNC_FLUSH):
    c = zlib.compressobj(level, zlib.DEFLATED, 31)
    if not flush_every:
        return c.compress(data) + c.flush()
    parts = []
    for k in range(0, len(data), flush_every):
        parts.append(c.compress(data[k:k + flush_every]) + c.flush(mode))
    return b"".join(parts) + c.flush()


def member_with_header(data):
    """FTEXT|FHCRC|FEXTRA|FNAME|FCOMMENT, then raw deflate, CRC32, ISIZE."""
    hdr = b"\x1f\x8b\x08" + bytes([0x1f]) + struct.pack("<I", 1700000000) + b"\x00\x03"
    extra = b"AB" + struct.pack("<H", 4) + b"xyzw"
    hdr += struct.pack("<H", len(extra)) + extra + b"name.fa\x00" + b"a comment\x00"
    hdr += struct.pack("<H", zlib.crc32(hdr) & 0xffff)
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = c.compress(data) + c.flush()
    return hdr + body + struct.pack("<II", zlib.crc32(data), len(data) & 0xffffffff)


def gzfile(name, blob):
    with open(os.path.join(out, name + ".fa.gz"), "wb") as f:
        f.write(blob)


cut = plain.index(b"\n>", len(plain) // 2) + 1  # a line boundary in the middle
mid = len(plain) // 3  # inside a line
gzfile("gz_stored", member(plain, level=0))
gzfile("gz_sync", member(plain, flush_every=1000))
gzfile("gz_full", member(plain, flush_every=777, mode=zlib.Z_FULL_FLUSH))
gzfile("gz_empty_first", member(b"") + member(plain))
gzfile("gz_empty_mid", member(plain[:cut]) + member(b"") + member(plain[cut:]))
gzfile("gz_empty_last", member(plain) + member(b""))
gzfile("gz_split_midline", member(plain[:mid]) + member(plain[mid:]))
gzfile("gz_header", member_with_header(plain))
gzfile("gz_nonl", member(plain[:-1]))
gzfile("gz_garbage", member(plain) + b"garbage\n")
gzfile("gz_trunc", member(plain)[:-20])
print("compat inputs written to", out)
