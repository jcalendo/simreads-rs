#!/usr/bin/env bash
# Differential tests on yeast-scale versions of the synthetic datasets (make_sim_datasets.py):
# ambiguous bases, lowercase and U injected into the yeast cDNA, skewed and sparse expression,
# and the derived quality references, at 2x10^5 to 10^6 reads.
# Usage: run_datasets.sh OUTDIR YEAST_FASTA_GZ [GENCODE_FASTA_GZ]
# With GENCODE, also a sparse profile (20 expressed transcripts out of ~670,000).
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
root="$here/../.."
O="$1"; Y="$2"; G="${3:-}"
mkdir -p "$O"
python3 -I "$here/make_sim_datasets.py" "$O/ds" "$root/assets/qualf/ref-quality-strings-20k-75bp-ERR1_59-SRR3649332.txt" "$Y" || exit 1
D=$O/ds; YI=$D/yeast_iupac.fa

Rscript -e "
suppressPackageStartupMessages(library(Rsubread))
w <- function(id, v, out) writeLines(paste(id, ifelse(is.na(v), 'NA', sprintf('%.17g', v)), sep = '\t'), out)
m <- scanFasta('$YI', TRUE, quiet = TRUE); n <- nrow(m)
set.seed(1); v <- rlnorm(n, 0, 2); v[sample.int(n, n %/% 3)] <- 0; v[sample.int(n, 50)] <- NA
w(m\$TranscriptID, v, '$O/yi.lognormal.tsv')
set.seed(2); w(m\$TranscriptID, 1e6 / sample.int(n)^1.3, '$O/yi.skew.tsv')
set.seed(3); v <- numeric(n); v[sample.int(n, 12)] <- runif(12, 0.5, 50); w(m\$TranscriptID, v, '$O/yi.sparse.tsv')
if (nzchar('$G')) {
  g <- scanFasta('$G', TRUE, quiet = TRUE); k <- nrow(g)
  set.seed(4); v <- numeric(k); v[sample.int(k, 20)] <- runif(20, 0.5, 50); w(g\$TranscriptID, v, '$O/g.sparse.tsv')
}" || exit 1

pass=0; fail=0
run() { if "$here/diff_sim.sh" "$O/sim" "$@"; then pass=$((pass+1)); else fail=$((fail+1)); fi; }
YL="fasta=$YI expr=$O/yi.lognormal.tsv simplify=1"
run yiupac_pe_ss0_truth $YL seed=101 lib=1e6 pe=1 truth=1
run yiupac_se_ss2       $YL seed=102 lib=1e6 ss=2
run yiupac_pe_ss1_rl100 $YL seed=103 lib=5e5 pe=1 ss=1 rl=100 min=100 truth=1
run yiupac_pe_noerr     $YL seed=104 lib=5e5 pe=1 err=0 truth=1
run yskew_pe            "fasta=$YI" expr=$O/yi.skew.tsv simplify=1 seed=105 lib=1e6 pe=1 truth=1
run ysparse_pe          "fasta=$YI" expr=$O/yi.sparse.tsv simplify=1 seed=106 lib=2e5 pe=1 truth=1
for q in binned lowq q0 phred64; do
  run yiupac_q_$q $YL seed=107 lib=2e5 pe=1 truth=1 qref=$D/q75_$q.txt
done
[ -n "$G" ] && run gencode_sparse_pe "fasta=$G" expr=$O/g.sparse.tsv simplify=1 seed=108 lib=2e5 pe=1 truth=1
echo "datasets: $pass passed, $fail failed"
[ $fail -eq 0 ]
