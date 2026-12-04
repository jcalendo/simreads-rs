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
run rl50_qgz       $E seed=8 rl=50 qref=$O/q50.txt.gz pe=1 lib=5000 "rerr=cannot open reference quality file" "serr=cannot open reference quality file"
run rl50_qwrong    $E seed=8 rl=50 qref=$O/q49.txt lib=500 "rerr=quality strings must be 50-byte long" "serr=quality strings must be 50-byte long"
run rl50_qempty    $E seed=8 rl=50 qref=$O/qempty.txt truth=1 lib=500
run rl50_noq       $E seed=8 rl=50 lib=500 "rerr=neither 100-bp nor 75-bp long" "serr=neither 100-bp nor 75-bp long"
run rl50_noq_noerr $E seed=8 rl=50 err=0 lib=500
# without sequencing errors simReads() drops quality.reference before checking it: a gzipped,
# wrong-length or missing file is ignored
run rl50_qgz_noerr     $E seed=8 rl=50 err=0 qref=$O/q50.txt.gz lib=500
run rl50_qwrong_noerr  $E seed=8 rl=50 err=0 qref=$O/q49.txt lib=500
run rl50_qmissing_noerr $E seed=8 rl=50 err=0 qref=$O/no_such_quality_file.txt lib=500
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
run err_rl_mismatch $E seed=23 rl=80 lib=100 "rerr=minimum fragment length cannot be lower than the output read length" "serr=minimum fragment length cannot be lower than the output read length"
run err_min_lt_rl  $E seed=24 rl=100 min=75 lib=100 "rerr=minimum fragment length cannot be lower than the output read length" "serr=minimum fragment length cannot be lower than the output read length"
run err_ss         $E seed=25 ss=3 lib=100 "rerr=strandSpecific must be 0, 1 or 2" "serr=strandSpecific must be 0, 1 or 2"
run err_lib0       $E seed=26 lib=0 "rerr=At least one read should be generated" "serr=At least one read should be generated"
run err_rl251      $E seed=27 rl=251 min=300 err=0 lib=10 "rerr=read length must be between 1 and 250" "serr=read length must be between 1 and 250"
# --- cases from the adversarial review (docs/VALIDATION.md) ---
# expression fields R reads specially: blank -> NA, "NAN" -> NaN, "1 000" -> 1000, "\v2" -> 2
Rscript -e "m <- Rsubread::scanFasta('$fa', FALSE, quiet=TRUE)
v <- c('1','  ','NAN','1 000','0.125',' 1e1','3','\v2','0.5','7','2','nan')
writeLines(paste(m\$TranscriptID, v, sep='\t'), '$O/ews.tsv')" || exit 1
run expr_whitespace  "fasta=$fa" expr=$O/ews.tsv seed=31 lib=2000 truth=1
run frag_nonint      $E seed=32 lib=2000 min=75.5 max=500.9 truth=1
run frag_min_lt_rl2  $E seed=33 lib=200 min=74.9 "rerr=minimum fragment length cannot be lower than the output read length" "serr=minimum fragment length cannot be lower than the output read length"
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
# --- gamma-density branches: (mean/sd)^2 - 1 in (5.25, 6.1], (6.1, 6.6], (6.6, 7.3] (R's stirlerr series)
run frag_ratio_2p60  $E seed=37 mean=260 sd=100 max=600 pe=1 truth=1 lib=20000
run frag_ratio_2p70  $E seed=38 mean=270 sd=100 max=600 pe=1 truth=1 lib=20000
run frag_ratio_2p86  $E seed=39 mean=200 sd=70 max=600 truth=1 lib=20000
# --- expression levels: extreme values, R's parser, and simReads()'s own checks
mkv() { local tag=$1; shift; awk -F'\t' -v vals="$*" 'BEGIN{n=split(vals,v," ")} {print $1 "\t" (NR<=n ? v[NR] : 1)}' "$O/e.tsv" > "$O/$tag.tsv"; }
mkv ev_subnormal 1 4.9e-324 1e-310 3
mkv ev_dominant 1e12 1e-12 1e-12 1e-12 1e-12 1e-12 1e-12 1e-12 1e-12 1e-12 1e-12 1e-12
mkv ev_syntax 0x10 1e+2 +3 0x1p-3 -0 .5 5. 1E1
mkv ev_negative 1 -2 3
mkv ev_inf 1 Inf 3
mkv ev_overflow 1e308 1e308 1e308
mkv ev_allna NA NA NA NA NA NA NA NA NA NA NA NA
sed 's/$/\r/' "$O/e.tsv" > "$O/ev_crlf.tsv"
{ printf '\357\273\277'; cat "$O/e.tsv"; } > "$O/ev_bom.tsv"
awk -F'\t' 'NR==2{$2="abc"}1' OFS='\t' "$O/e.tsv" > "$O/ev_nonnum.tsv"
for t in ev_subnormal ev_dominant ev_syntax ev_crlf ev_bom; do run $t "fasta=$fa" expr=$O/$t.tsv seed=40 lib=2000 truth=1; done
run ev_negative  "fasta=$fa" expr=$O/ev_negative.tsv seed=41 lib=100 "rerr=Negative expression values are not allowed" "serr=Negative expression values are not allowed"
run ev_inf       "fasta=$fa" expr=$O/ev_inf.tsv seed=41 lib=100 "rerr=NA in probability vector" "serr=NA in probability vector"
run ev_overflow  "fasta=$fa" expr=$O/ev_overflow.tsv seed=41 lib=100 "rerr=NA in probability vector" "serr=NA in probability vector"
run ev_allna     "fasta=$fa" expr=$O/ev_allna.tsv seed=41 lib=100 "rerr=expression levels are all zero" "serr=expression levels are all zero"
run ev_nonnum    "fasta=$fa" expr=$O/ev_nonnum.tsv seed=41 lib=100 "rerr=expected 'a real', got 'abc'" "serr='abc' is not a number"
# --- other argument checks in simReads() and .simFragments()
run lib_2p31     $E seed=42 lib=2147483648 "rerr=missing value where TRUE/FALSE needed" "serr=missing value where TRUE/FALSE needed \(library.size"
run lib_over_1e8 $E seed=42 lib=100000001 "rerr=more than 100 million reads" "serr=more than 100 million reads"
run lib_nan      $E seed=42 lib=NaN "rerr=missing value where TRUE/FALSE needed" "serr=missing value where TRUE/FALSE needed \(library.size"
run rl0          $E seed=42 rl=0 lib=100 "rerr=read length must be between 1 and 250" "serr=read length must be between 1 and 250"
run rl0_4        $E seed=42 rl=0.4 err=0 lib=100 "rerr=read length must be between 1 and 250" "serr=read length must be between 1 and 250"
run max_lt_min   $E seed=42 min=200 max=150 lib=100 "rerr=Maximum fragment length must be greater than or equal to the minimum" "serr=Maximum fragment length must be greater than or equal to the minimum"
run mean_lt1     $E seed=42 mean=0.5 lib=100 "rerr=Mean fragment length must be >= 1" "serr=Mean fragment length must be >= 1"
run mean_nan     $E seed=42 mean=NaN lib=100 "rerr=missing value where TRUE/FALSE needed" "serr=missing value where TRUE/FALSE needed \(fragment.length.mean"
run min_nan      $E seed=42 min=NaN lib=100 "rerr=missing value where TRUE/FALSE needed" "serr=missing value where TRUE/FALSE needed"
run max_inf      $E seed=42 max=Inf lib=100 "rerr='to' must be a finite number" "serr='to' must be a finite number"
run minmax_3e9   $E seed=42 min=3e9 max=4e9 lib=100 "rerr='from' must be a finite number" "serr='from' must be a finite number"
# sd = 0 or Inf: sd = 0 makes R's dgamma NaN (scale 0); sd = Inf makes it -Inf everywhere (shape 0) and the
# mean-centring in .simFragments() turns that into NaN. Either way rmultinom stops, and so does simreads
run sd_zero      $E seed=42 sd=0 lib=100 "rerr=NA in probability vector" "serr=NA in probability vector"
run sd_inf       $E seed=42 sd=Inf lib=100 "rerr=NA in probability vector" "serr=NA in probability vector"
# --- malformed FASTA files in a simulation (scanFasta()'s checks, run by simReads())
fasim() { local f=$1; shift
  Rscript -e "m <- tryCatch(Rsubread::scanFasta('$root/tests/data/edge/$f.fa', FALSE, quiet=TRUE), error=function(e) NULL)
    writeLines(if (is.null(m)) character(0) else paste(m\$TranscriptID, 1, sep='\t'), '$O/fa_$f.tsv')" >/dev/null 2>&1
  run "fa_$f" "fasta=$root/tests/data/edge/$f.fa" expr=$O/fa_$f.tsv seed=43 lib=200 rl=10 min=10 max=40 mean=20 sd=5 err=0 "$@"; }
# empty.fa: scanFasta() gives no rows, so the table is one row with an empty ID; simReads() then
# gets a zero-length expression vector and stops in rmultinom
fasim empty       "rerr=no positive probabilities" "serr=the FASTA file contains no transcripts"
fasim dup_name    "rerr=duplicate sequence name was found : 'a'" "serr=duplicate sequence name was found : 'a'"
fasim header_only "rerr=a transcript has no sequence: 'a'" "serr=a transcript has no sequence: 'a'"
fasim empty_name  "rerr=a transcript has no sequence" "serr=a transcript has no sequence"
fasim leading_seq "rerr=did not start correctly" "serr=did not start correctly"
# --- synthetic transcriptomes and quality references (make_sim_datasets.py; fixed seed)
python3 -I "$here/make_sim_datasets.py" "$O/ds" "$root/assets/qualf/ref-quality-strings-20k-75bp-ERR1_59-SRR3649332.txt" || exit 1
D=$O/ds
I="fasta=$D/synth_iupac.fa"
run syn_iupac_se_ss0      $I expr=$D/iupac_lognormal.tsv seed=50 lib=50000
run syn_iupac_pe_ss1      $I expr=$D/iupac_lognormal.tsv seed=51 lib=50000 pe=1 ss=1 truth=1
run syn_iupac_pe_ss2      $I expr=$D/iupac_lognormal.tsv seed=52 lib=50000 pe=1 ss=2 truth=1
run syn_iupac_pe_rl100    $I expr=$D/iupac_lognormal.tsv seed=53 lib=30000 pe=1 rl=100 min=100
run syn_iupac_noerr       $I expr=$D/iupac_lognormal.tsv seed=54 lib=30000 pe=1 err=0 truth=1
run syn_skew_pe           $I expr=$D/iupac_skew.tsv seed=55 lib=50000 pe=1 truth=1
run syn_sparse_pe         $I expr=$D/iupac_sparse.tsv seed=56 lib=20000 pe=1 truth=1
run syn_short_pe          "fasta=$D/synth_short.fa" expr=$D/short_all1.tsv seed=57 lib=50000 pe=1 truth=1
run syn_short_se_narrow   "fasta=$D/synth_short.fa" expr=$D/short_all1.tsv seed=58 lib=30000 rl=50 min=100 max=300 mean=200 sd=60 err=0 truth=1
for q in binned lowq q0 phred64; do
  run syn_q_$q $I expr=$D/iupac_lognormal.tsv seed=59 lib=20000 pe=1 truth=1 qref=$D/q75_$q.txt
done
run syn_q_crlf  $I expr=$D/iupac_lognormal.tsv seed=60 lib=500 qref=$D/q75_crlf.txt "rerr=quality strings must be 75-byte long" "serr=quality strings must be 75-byte long"
run syn_q_mixed $I expr=$D/iupac_lognormal.tsv seed=60 lib=500 qref=$D/q75_mixed.txt "rerr=quality strings must be 75-byte long" "serr=quality strings must be 75-byte long"
echo "sim grid: $pass passed, $fail failed"
[ $fail -eq 0 ]
