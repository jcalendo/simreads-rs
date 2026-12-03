#!/usr/bin/env bash
# Grid of differential tests on the synthetic FASTA (parameter coverage).
# Usage: run_sim_grid.sh OUTDIR
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
root="$here/../.."
O="$1"; mkdir -p "$O"
fa="$root/tests/data/edge/basic.fa"
# expression tables (exact decimals) for plain and simplified names
Rscript -e "
m <- Rsubread::scanFasta('$fa', FALSE, quiet=TRUE); m2 <- Rsubread::scanFasta('$fa', TRUE, quiet=TRUE)
v <- c(1, 2.5, 0, 4, 0.125, 10, 3, 1, 0.5, 7, 2, 1)
write.table(data.frame(m\$TranscriptID, v), '$O/e.tsv', sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
write.table(data.frame(m2\$TranscriptID, v), '$O/es.tsv', sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
w <- v; w[2] <- NA; w[5] <- 0
write.table(data.frame(m\$TranscriptID, w), '$O/ena.tsv', sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
" || exit 1
# custom quality references: 50bp (plain + gz), wrong-length file
cut -c1-50 "$root/assets/qualf/ref-quality-strings-20k-75bp-ERR1_59-SRR3649332.txt" | head -3000 > "$O/q50.txt"
gzip -c "$O/q50.txt" > "$O/q50.txt.gz"
cut -c1-49 "$O/q50.txt" > "$O/q49.txt"
: > "$O/qempty.txt"
pass=0; fail=0
run() { if "$here/diff_sim.sh" "$O" "$@"; then pass=$((pass+1)); else fail=$((fail+1)); fi; }
E="fasta=$fa expr=$O/e.tsv"
for seed in 1 42 -7; do
  for pe in 0 1; do
    for ss in 0 1 2; do
      run "s${seed}_pe${pe}_ss${ss}" $E seed=$seed pe=$pe ss=$ss lib=3000
      run "s${seed}_pe${pe}_ss${ss}_truth" $E seed=$seed pe=$pe ss=$ss truth=1 lib=3000
    done
  done
done
run noerr_pe       $E seed=5 pe=1 err=0 truth=1 lib=5000
run noerr_se       $E seed=6 err=0 lib=5000
run rl100          $E seed=7 rl=100 min=100 pe=1 truth=1 lib=5000
run rl50_q         $E seed=8 rl=50 qref=$O/q50.txt pe=1 lib=5000
run rl50_qgz       $E seed=8 rl=50 qref=$O/q50.txt.gz pe=1 lib=5000
run rl50_qwrong    $E seed=8 rl=50 qref=$O/q49.txt lib=500
run rl50_qempty    $E seed=8 rl=50 qref=$O/qempty.txt truth=1 lib=500
run rl50_noq       $E seed=8 rl=50 lib=500
run rl50_noq_noerr $E seed=8 rl=50 err=0 lib=500
run simplify       "fasta=$fa" expr=$O/es.tsv simplify=1 seed=9 truth=1 pe=1 lib=4000
run na_expr        "fasta=$fa" expr=$O/ena.tsv seed=10 lib=4000
run lib1           $E seed=11 lib=1
run lib1_pe        $E seed=12 lib=1 pe=1 truth=1
run lib_frac       $E seed=13 lib=999.5
run frag_wide      $E seed=14 min=30 max=2000 mean=300 sd=200 rl=30 err=0 pe=1 truth=1
run frag_shape_lt1 $E seed=15 min=75 max=1000 mean=180 sd=400 truth=1
run frag_shape_s   $E seed=16 min=75 max=600 mean=150 sd=70 truth=1
run frag_narrow    $E seed=17 min=150 max=151 mean=150 sd=2 rl=100 truth=1 pe=1
run frag_minmax    $E seed=18 min=75 max=75 truth=1
run sd_negative    $E seed=19 sd=-40 truth=1
run gz_input       "fasta=$root/tests/data/edge/basic.fa.gz" expr=$O/e.tsv seed=20 truth=1
run bgzip_input    "fasta=$root/tests/data/edge/basic.bgzip.fa.gz" expr=$O/e.tsv seed=21 truth=1
run big_lib        $E seed=22 lib=200000 pe=1
run err_rl_mismatch $E seed=23 rl=80 lib=100
run err_min_lt_rl  $E seed=24 rl=100 min=75 lib=100
run err_ss         $E seed=25 ss=3 lib=100
run err_lib0       $E seed=26 lib=0
run err_rl251      $E seed=27 rl=251 min=300 err=0 lib=10
# --- cases from the adversarial review (docs/VALIDATION.md) ---
# expression fields R reads specially: blank -> NA, "NAN" -> NaN, "1 000" -> 1000, "\v2" -> 2
Rscript -e "m <- Rsubread::scanFasta('$fa', FALSE, quiet=TRUE)
v <- c('1','  ','NAN','1 000','0.125',' 1e1','3','\v2','0.5','7','2','nan')
writeLines(paste(m\$TranscriptID, v, sep='\t'), '$O/ews.tsv')" || exit 1
run expr_whitespace  "fasta=$fa" expr=$O/ews.tsv seed=31 lib=2000 truth=1
run frag_nonint      $E seed=32 lib=2000 min=75.5 max=500.9 truth=1
run frag_min_lt_rl2  $E seed=33 lib=200 min=74.9
run ss_double        $E seed=34 lib=500 ss=1.0
# names that read.delim keeps as text although they look logical/numeric
mkn() { local tag=$1; shift; : > "$O/$tag.fa"; : > "$O/$tag.tsv"; local i=0
  for n in "$@"; do i=$((i+1)); printf '>%s\n%s\n' "$n" "$(head -c 2000 "$fa" | grep -v '>' | tr -d '\n' | head -c 600)" >> "$O/$tag.fa"
    printf '%s\t%d\n' "$n" "$i" >> "$O/$tag.tsv"; done; }
mkn names_true1 TRUE 1; mkn names_tf true false; mkn names_Ftrue F true
for t in names_true1 names_tf names_Ftrue; do run $t "fasta=$O/$t.fa" expr=$O/$t.tsv seed=35 lib=200 rl=50 truth=1 err=0; done
# gzipped FASTA whose empty line triggers the seekgz_gets line merge (docs/FIDELITY.md section 3)
printf '>a\nACGT\nACGT\nACGT\nACGT\n\nACGT\n>b\nGGGG\nTTTT\nCCCC\n' | gzip -n -c > "$O/gzmerge.fa.gz"
printf 'a\t1\n' > "$O/gzmerge.tsv"
run gz_blank_merge "fasta=$O/gzmerge.fa.gz" expr=$O/gzmerge.tsv seed=36 rl=10 min=10 max=30 mean=20 sd=5 truth=1 lib=500 err=0
echo "sim grid: $pass passed, $fail failed"
[ $fail -eq 0 ]
