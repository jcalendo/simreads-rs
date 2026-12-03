#!/usr/bin/env bash
# Regression cases: real quality references at 50, 125 and 150 bp (ENCODE-derived, from
# https://github.com/plbaldoni/TranscriptDE-code/tree/main/code/pkg/qualf), vs Rsubread.
# Usage: run_qualf.sh OUTDIR YEAST_FASTA
# The files are downloaded into OUTDIR/qualf and checked against pinned SHA-256 sums
# (they are not stored in this repository). Set QUALF_DIR to use a local copy instead.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
O="$1"; Y="$2"
mkdir -p "$O"; O="$(cd "$O" && pwd)"; Y="$(cd "$(dirname "$Y")" && pwd)/$(basename "$Y")"
Q="${QUALF_DIR:-$O/qualf}"; mkdir -p "$Q"
base=https://raw.githubusercontent.com/plbaldoni/TranscriptDE-code/refs/heads/main/code/pkg/qualf
sum() { shasum -a 256 "$1" 2>/dev/null | cut -d' ' -f1 || sha256sum "$1" | cut -d' ' -f1; }
fetch() { # name sha256 length
  f="$Q/$1.txt"
  [ -f "$f" ] || curl -fsSL -o "$f" "$base/$1.txt" || { echo "cannot download $1" >&2; exit 2; }
  [ "$(sum "$f")" = "$2" ] || { echo "checksum mismatch for $f" >&2; exit 2; }
  [ "$(awk -v n="$3" 'length($0)!=n' "$f" | wc -l | tr -d ' ')" = 0 ] || { echo "$f: unexpected line length" >&2; exit 2; }
}
q50=ref-quality-strings-20k-50bp-ENCFF713MNU
q125=ref-quality-strings-20k-125bp-ENCFF126GLV
q150=ref-quality-strings-20k-150bp-ENCFF102BXZ
fetch $q50  0223d6e3470b832223561380891e33c808851a08d2632b22b29bb4cf5750b293 50
fetch $q125 73b4d8c571cbc2807a5f435590997490d51103614ce5b71bd01de3960b9200ad 125
fetch $q150 7da7f84596d4e9f414c87de44c473064b1b16834ff4b3d7cd4cc7bc5aac4511d 150

Rscript -e "
suppressPackageStartupMessages(library(Rsubread))
m <- scanFasta('$Y', TRUE, quiet = TRUE)
set.seed(1); n <- nrow(m)
v <- rlnorm(n, 0, 2); v[sample.int(n, n %/% 3)] <- 0; v[sample.int(n, 50)] <- NA
s <- ifelse(is.na(v), 'NA', ifelse(seq_len(n) %% 2 == 0, sprintf('%.17g', v), sprintf('%.15g', v)))
writeLines(paste(m\$TranscriptID, s, sep = '\t'), '$O/yeast.s.tsv')" || exit 1

pass=0; fail=0
run() { if "$here/diff_sim.sh" "$O/sim" "$@"; then pass=$((pass+1)); else fail=$((fail+1)); fi; }
YE="fasta=$Y expr=$O/yeast.s.tsv simplify=1"
run q50_se  $YE seed=501  rl=50  min=50  max=600 mean=250 sd=60 qref=$Q/$q50.txt  lib=200000
run q50_pe  $YE seed=502  rl=50  min=50  max=600 mean=250 sd=60 qref=$Q/$q50.txt  lib=200000 pe=1 truth=1
run q125_se $YE seed=1251 rl=125 min=125 max=700 mean=300 sd=60 qref=$Q/$q125.txt lib=200000
run q125_pe $YE seed=1252 rl=125 min=125 max=700 mean=300 sd=60 qref=$Q/$q125.txt lib=200000 pe=1 ss=1 truth=1
run q150_se $YE seed=1501 rl=150 min=150 max=700 mean=320 sd=60 qref=$Q/$q150.txt lib=200000
run q150_pe $YE seed=1502 rl=150 min=150 max=700 mean=320 sd=60 qref=$Q/$q150.txt lib=200000 pe=1 ss=2 truth=1
echo "run_qualf: $pass passed, $fail failed"
[ $fail = 0 ]
