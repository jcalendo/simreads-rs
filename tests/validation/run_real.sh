#!/usr/bin/env bash
# Differential tests on real transcriptomes (human GENCODE, yeast Ensembl cDNA).
# Usage: run_real.sh OUTDIR GENCODE_FASTA YEAST_FASTA
# Expression tables are drawn in R (log-normal, with zeros and NAs) and written
# with 15-17 significant digits, so the values exercise R_strtod's rounding.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
O="$1"; G="$2"; Y="$3"
mkdir -p "$O"
"$here/diff_scan.sh" "$O/scan" "$Y" "$G" || scanfail=1

Rscript -e "
suppressPackageStartupMessages(library(Rsubread))
mk <- function(fa, simplify, out, seed) {
  m <- scanFasta(fa, simplify, quiet = TRUE)
  set.seed(seed); n <- nrow(m)
  v <- rlnorm(n, 0, 2); v[sample.int(n, n %/% 3)] <- 0; v[sample.int(n, 50)] <- NA
  s <- ifelse(is.na(v), 'NA', ifelse(seq_len(n) %% 2 == 0, sprintf('%.17g', v), sprintf('%.15g', v)))
  writeLines(paste(m\$TranscriptID, s, sep = '\t'), out)
}
mk('$Y', TRUE, '$O/yeast.s.tsv', 1)
mk('$Y', FALSE, '$O/yeast.tsv', 4)
mk('$G', TRUE, '$O/gencode.s.tsv', 2)
mk('$G', FALSE, '$O/gencode.tsv', 3)
" || exit 1

pass=0; fail=0
run() { if "$here/diff_sim.sh" "$O/sim" "$@"; then pass=$((pass+1)); else fail=$((fail+1)); fi; }
YE="fasta=$Y expr=$O/yeast.s.tsv simplify=1"
YF="fasta=$Y expr=$O/yeast.tsv"
GS="fasta=$G expr=$O/gencode.s.tsv simplify=1"
GF="fasta=$G expr=$O/gencode.tsv"
run yeast_se_ss0        $YE seed=1 lib=1e6
run yeast_pe_ss1_truth  $YE seed=2 lib=1e6 pe=1 ss=1 truth=1
run yeast_pe_ss2_rl100  $YE seed=3 lib=1e6 pe=1 ss=2 rl=100 min=100
run yeast_se_noerr      $YE seed=4 lib=5e5 err=0 truth=1
run yeast_pe_frag       $YE seed=5 lib=5e5 pe=1 min=50 max=800 mean=250 sd=80 rl=50 err=0
# a header contains a '"': R mangles the name and crashes; simreads refuses (both must error)
# The Ensembl yeast headers contain '"': Rsubread aborts, simreads refuses (docs/FIDELITY.md section 7)
run yeast_full_names    $YF seed=6 lib=1e4 "rerr=unsatisfied assertion in RsimReads.c" "serr=contains a quote, tab, carriage return or line break"
run gencode_s_pe_ss0    $GS seed=20261202 lib=1e6 pe=1 truth=1
run gencode_s_se_ss2    $GS seed=7 lib=1e6 ss=2
run gencode_full_pe_ss1 $GF seed=-3 lib=1e6 pe=1 ss=1 truth=1 rl=100 min=100
run gencode_s_pe_10M    $GS seed=8 lib=1e7 pe=1
echo "real data: $pass passed, $fail failed"
[ $fail -eq 0 ] && [ -z "${scanfail:-}" ]
