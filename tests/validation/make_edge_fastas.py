#!/usr/bin/env python3
"""Generate the synthetic edge-case FASTA corpus used by the differential tests.

Usage: make_edge_fastas.py OUTDIR

These files exercise parsing corner cases. They are *not* evidence of
scientific validity; the real-data tests are. They do not try to mimic real
sequence: they only pin down Rsubread's parsing behaviour (see docs/FIDELITY.md §3).
"""
import gzip
import os
import random
import subprocess
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(20261202)


def seq(n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))


def wrap(s, w=60):
    return "\n".join(s[i:i + w] for i in range(0, len(s), w)) + "\n"


def w(name, data):
    with open(os.path.join(out, name), "wb") as f:
        f.write(data if isinstance(data, bytes) else data.encode())


# 1. basic: multi-line, lowercase, IUPAC, N, duplicated sequences, varied lengths
s_dup = seq(300)
recs = [
    ("tx1", seq(1000)), ("tx2|gene2|extra info", seq(77).lower()), ("tx3 desc here", s_dup),
    ("tx4", s_dup.lower()), ("tx5", seq(250, "ACGTNRYKMSWacgtn")), ("tx6", seq(75)), ("tx7", s_dup),
    ("tx8", seq(2000)), ("tx9", seq(120)), ("tx10", seq(499)), ("tx11", seq(500)), ("tx12", seq(501)),
]
basic = "".join(f">{n}\n{wrap(s, rng.choice([50, 60, 70, 80]))}" for n, s in recs)
w("basic.fa", basic)
with gzip.open(os.path.join(out, "basic.fa.gz"), "wb") as f:
    f.write(basic.encode())
# multi-member gzip (bgzip)
w("basic_bgzip_src.fa", basic)
subprocess.run(["bgzip", "-f", "-@1", os.path.join(out, "basic_bgzip_src.fa")], check=True)
os.replace(os.path.join(out, "basic_bgzip_src.fa.gz"), os.path.join(out, "basic.bgzip.fa.gz"))
# two concatenated gzip members
half = len(basic) // 2
cut = basic.rfind(">", 0, half)
with open(os.path.join(out, "basic.concat.fa.gz"), "wb") as f:
    f.write(gzip.compress(basic[:cut].encode()))
    f.write(gzip.compress(basic[cut:].encode()))

# 2. one-line-per-sequence (long lines at the limit)
w("line997.fa", ">a\n" + "A" * 997 + "\n>b\n" + "C" * 10 + "\n")      # 998 bytes incl \n: OK
w("line998.fa", ">a\n" + "A" * 998 + "\n>b\n" + "C" * 10 + "\n")      # 999 bytes: error
w("hdr997.fa", ">" + "n" * 996 + "\nACGT\n")                           # header line 998 bytes: OK
w("hdr998.fa", ">" + "n" * 997 + "\nACGT\n")                           # 999 bytes: error

# 3. structural oddities
w("no_trailing_nl.fa", ">a\nACGT\n>b\nACGT")
w("crlf.fa", ">a desc\r\nACGTACGT\r\nACGT\r\n>b\r\nGGGG\r\n")
w("blank_lines.fa", ">a\nACGT\n\nACGT\n>b\n\nGG\n")
w("leading_seq.fa", "ACGTACGT\n>a\nAC\n>b\nGGG\n")
w("leading_seq_empty_first.fa", "ACGTACGT\n>a\n>b\nGGG\n")
w("leading_blank.fa", "\n>a\nACGT\n")
w("empty_tx_middle.fa", ">a\nACGT\n>b\n>c\nGG\n")
w("empty_tx_last.fa", ">a\nACGT\n>b\n")
w("dup_name.fa", ">a\nACGT\n>a\nGG\n")
w("dup_name_simplify.fa", ">a|x\nACGT\n>a|y\nGG\n")
w("empty_name.fa", ">\nACGT\n>b\nGG\n")
w("header_only.fa", ">a\n")
w("empty.fa", "")
w("one_byte.fa", "\n")
w("two_bytes.fa", ">a")
w("space_pipe_names.fa", ">a b|c\nACGT\n>d|e f\nGG\n> lead\nTT\n>tab\tname\nCC\n")
w("quote_names.fa", '>a"b\nACGT\n>c\nGG\n')
w("numeric_names.fa", ">1\nACGT\n>2\nGGCC\n")
w("utf8_lower.fa", ">é\nacgtñ\n")
# 4. after the line-width error (Rsubread closes the open transcript: a second error when it
# has no sequence yet); a gzip file whose first deflate block is corrupt (seekgz_open() fails)
w("lw_noseq.fa", ">a\n" + "A" * 1200 + "\n")
w("lw_after_seq.fa", ">a\nACGT\n>b\nACGT\n" + "A" * 1200 + "\n")
w("gz_corrupt_start.fa.gz", b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03garbagegarbage")
# names that are not UTF-8 in Rsubread's messages (printed byte for byte)
w("dup_name_raw.fa", b">z\xff\nAC\n>z\xff\nAC\n")
w("lw_noseq_raw.fa", b">x\nACGT\n>z\xff\xfeq\n" + b"A" * 1200 + b"\n")
# gzip headers and trailers cut short: Rsubread reads missing bytes as -1 and carries on
# (CRC32/ISIZE are never checked); stray bytes after the last member are read past
gz_plain = "".join(">g%d\n%s" % (i, wrap(seq(rng.randint(30, 900)))) for i in range(40)).encode()
gz_member = gzip.compress(gz_plain, mtime=0)
w("gz_trailer_cut4.fa.gz", gz_member[:-4])
w("gz_trailer_cut8.fa.gz", gz_member[:-8])
w("gz_hdr_only7.fa.gz", b"\x1f\x8b\x08\x00\x00\x00\x00")
w("gz_hdr_fextra_cut.fa.gz", b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\x03\x05")
w("gz_later_hdr_cut.fa.gz", gz_member + b"\x1f\x8b\x08\x00\x00")
w("gz_later_stray2.fa.gz", gz_member + b"\x00\x01")
# bytes after the last member that Rsubread inflates (after inflateReset) to nothing
small_member = gzip.compress(b">a\nACGT\n>b\nACGT\n", 6, mtime=0)
w("gz_after_partial_block.fa.gz", small_member + b"XX\x00")
w("gz_after_empty_block.fa.gz", small_member + b"XX\x03\x00")
# ... and to an empty deflate stream: Rsubread then reads a trailer and a header, as after a
# member (a real member after it is read too)
w("gz_after_stream_end.fa.gz", small_member + b"XX\x03\x00" + b"\x00" * 8)
w("gz_after_stream_end_member.fa.gz", small_member + b"XX\x03\x00" + b"\x00" * 8 + gzip.compress(b">c\nGGCC\n", 6, mtime=0))
w("gz_after_stream_end_twice.fa.gz", small_member + (b"XX\x03\x00" + b"\x00" * 8) * 2 + small_member)
# many garbage streams in a row (read incrementally from the input buffer; linear time)
w("gz_after_stream_end_many.fa.gz", small_member + (b"XX\x03\x00" + b"\x00" * 8) * 5000 + gzip.compress(b">c\nGGCC\n", 6, mtime=0))
print("ok")
