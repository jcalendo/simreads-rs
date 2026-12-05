#!/usr/bin/env bash
# Compatibility cases at the edges of what Rsubread's simReads() accepts, vs Rsubread:
# CRLF FASTA, unusual transcript names, a fragment-length sweep, short transcripts,
# quality-file quirks, argument boundaries, gzip containers. Inputs come from
# make_compat_inputs.py (deterministic). Each case goes through diff_sim.sh: identical
# output, or both fail for the named reasons.
# Usage: run_compat.sh OUTDIR [GENCODE_FASTA_GZ]
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
O="$1"; G="${2:-}"
mkdir -p "$O"; O="$(cd "$O" && pwd)"; I="$O/in"
python3 -I "$here/make_compat_inputs.py" "$I" >/dev/null || exit 2
python3 -I "$here/make_gz_blank_fastas.py" "$O/gzc" >/dev/null || exit 2
pass=0; fail=0
run() { if "$here/diff_sim.sh" "$O/sim" "$@"; then pass=$((pass+1)); else fail=$((fail+1)); fi; }
F() { echo "fasta=$I/$1.fa expr=$I/$1.tsv"; }
mangled="contains a quote, tab, carriage return or line break"
# names that the expression table cannot hold either: simreads stops at the table first,
# as R stops at the levels first (the reference harness's read.delim() is more lenient)
mangled_tsv="$mangled|carriage return inside a line|more than two columns"
assert="unsatisfied assertion in RsimReads.c|caught segfault"
crash="caught segfault|double free or corruption|free\(\)|corrupted"
# scanFasta() mangles the table for these names; R then stops in .simFragments() or crashes
garbled="$assert|NA in probability vector|no positive probabilities"
nap="NA in probability vector"

echo "== A. CRLF line endings"
for pe in 0 1; do for ss in 0 1 2; do
  run "crlf_s_pe${pe}_ss$ss" $(F s_crlf) simplify=1 pe=$pe ss=$ss truth=$((ss % 2)) seed=$((100 + 3 * pe + ss)) lib=3000
done; done
run crlf_s_noerr $(F s_crlf) simplify=1 pe=1 err=0 truth=1 seed=110 lib=3000
run crlf_plain   $(F crlf) seed=111 lib=1000 "rerr=$garbled" "serr=$mangled_tsv"

echo "== B. transcript names"
run n_na_mid            $(F n_na_mid) seed=201 pe=1 truth=1 lib=3000
run n_na_first          $(F n_na_first) seed=202 truth=1 lib=3000
run n_dbl_then_text     $(F n_dbl_then_text) seed=203 truth=1 lib=3000
run n_lead_space        $(F n_lead_space) seed=204 pe=1 truth=1 lib=3000
run n_utf8              $(F n_utf8) seed=205 pe=1 truth=1 lib=3000
run n_long              $(F n_long) seed=206 pe=1 truth=1 lib=3000
run n_special           $(F n_special) seed=207 truth=1 lib=3000
run n_nbsp_only         $(F n_nbsp_only) seed=208 truth=1 lib=3000
run n_ideo_space_only   $(F n_ideo_space_only) seed=209 truth=1 lib=3000
run n_ideo_space_first  $(F n_ideo_space_first) seed=210 truth=1 lib=3000
run n_latin1_second     $(F n_latin1_second) seed=211 pe=1 truth=1 lib=3000
run n_hash_first        $(F n_hash_first) seed=212 truth=1 lib=3000
run n_latin1_first      $(F n_latin1_first) seed=213 lib=100 "rerr=invalid multibyte string at '<e9>tx'" "serr=invalid multibyte string at '<e9>tx'"
run n_int_latin1        $(F n_int_latin1) seed=214 lib=100 "rerr=invalid multibyte string at '<e9>'" "serr=invalid multibyte string at '<e9>'"
run n_tf                $(F n_tf) seed=215 lib=100 "rerr=$assert" "serr=would read these transcript names as Logical"
run n_int               $(F n_int) seed=216 lib=100 "rerr=$assert" "serr=would read these transcript names as Integer"
run n_quote             $(F n_quote) seed=217 lib=100 "rerr=$garbled" "serr=$mangled"
run n_tab               $(F n_tab) seed=218 lib=100 "rerr=$garbled" "serr=$mangled_tsv"
run n_newline           $(F n_newline) seed=219 lib=100 "rerr=$assert" "serr=$mangled"

echo "== C. fragment lengths"
i=0
for sd in 1 1.25 1.5 1.75 2 2.25 2.5 2.75 3 3.25 3.5 3.75 4 4.25 4.5 4.75 5 5.25 5.5 5.75 6 6.25 6.5 6.75 7 7.25 7.5 7.75 8; do
  # at mean 180, sd <= 3.25 overflows exp(dgamma - mean) in .simFragments()
  e=(); case $sd in 1|1.*|2|2.*|3|3.25) e=("rerr=$nap" "serr=$nap");; esac
  i=$((i + 1)); run "frag_sd$sd" $(F frag) seed=$((320 + i)) mean=180 sd=$sd lib=3000 err=0 ${e[@]+"${e[@]}"}
done
run frag_mean1000   $(F frag) seed=301 mean=1000 sd=100 lib=3000 pe=1
run frag_mean30     $(F frag) seed=302 mean=30 sd=10 lib=3000 pe=1
run frag_mean_eq_sd $(F frag) seed=303 mean=40 sd=40 lib=3000
run frag_mean1      $(F frag) seed=304 mean=1 sd=40 lib=3000
run frag_min_eq_max $(F frag) seed=305 min=200 max=200 mean=200 sd=0.1 lib=3000 pe=1
run frag_min_max_76 $(F frag) seed=306 min=75 max=76 lib=3000 pe=1 truth=1
run frag_max_huge   $(F frag) seed=307 max=100000 mean=3000 sd=2000 lib=3000 pe=1
run frag_sd_tiny    $(F frag) seed=308 sd=1e-9 lib=3000 "rerr=$nap" "serr=$nap"
run frag_sd_huge    $(F frag) seed=309 sd=1e4 lib=3000
run frag_sd_neg     $(F frag) seed=311 sd=-40 lib=3000 pe=1
for v in 0 -0 Inf NaN; do run "frag_sd_$v" $(F frag) seed=310 sd=$v lib=300 "rerr=$nap" "serr=$nap"; done
run frag_mean_inf   $(F frag) seed=312 mean=Inf lib=300 "rerr=$nap" "serr=$nap"

echo "== D. short transcripts"
for ss in 1 2; do for pe in 0 1; do
  run "short_ss${ss}_pe$pe" $(F short) seed=4$ss$pe ss=$ss pe=$pe truth=1 qref=$I/q_rl75_mixed.txt lib=3000
done; done
run short_min_max_rl $(F short) seed=430 min=75 max=75 mean=75 sd=5 pe=1 lib=3000

echo "== E. quality references"
run q_rl1_one      $(F frag) seed=501 rl=1 min=1 qref=$I/q_rl1_one.txt lib=3000 pe=1 truth=1
# the first fgets of a plain file returns 2 more bytes, so "I\nI\n" is one 4-byte chunk
qlen() { echo "rerr=quality.strings.must.be.$1-byte.long serr=quality.strings.must.be.$1-byte.long"; }
run q_rl1_many     $(F frag) seed=502 rl=1 min=1 qref=$I/q_rl1_many.txt lib=3000 pe=1 $(qlen 1)
run q_rl2_many     $(F frag) seed=503 rl=2 min=2 qref=$I/q_rl2_many.txt lib=3000
run q_rl75_one     $(F frag) seed=504 qref=$I/q_rl75_one.txt lib=3000
run q_rl75_onebyte $(F frag) seed=505 qref=$I/q_rl75_onebyte.txt lib=3000
run q_rl75_bom     $(F frag) seed=506 qref=$I/q_rl75_bom.txt lib=3000 $(qlen 75)
run q_rl75_low     $(F frag) seed=507 qref=$I/q_rl75_lowbytes.txt lib=3000 pe=1
run q_rl75_high    $(F frag) seed=508 qref=$I/q_rl75_highbytes.txt lib=3000 pe=1
run q_rl75_8bit    $(F frag) seed=509 qref=$I/q_rl75_8bit.txt lib=3000 pe=1
run q_rl74_first77 $(F frag) seed=510 rl=74 min=74 qref=$I/q_rl74_first77.txt lib=3000 $(qlen 74)
run q_rl249_one    $(F frag) seed=511 rl=249 min=249 max=3000 mean=800 sd=200 qref=$I/q_rl249_one.txt lib=2000
run q_rl249_many   $(F frag) seed=512 rl=249 min=249 max=3000 mean=800 sd=200 qref=$I/q_rl249_many.txt lib=2000 pe=1 $(qlen 249)
run q_rl250_one    $(F frag) seed=513 rl=250 min=250 max=3000 mean=800 sd=200 qref=$I/q_rl250_one.txt lib=2000
run q_rl100_crlf   $(F frag) seed=514 rl=100 min=100 qref=$I/q_rl100_crlf.txt lib=2000 $(qlen 100)

echo "== F. argument boundaries"
run rl1_noerr   $(F frag) seed=601 rl=1 min=1 err=0 lib=3000 pe=1 truth=1
run rl2_noerr   $(F frag) seed=602 rl=2 min=2 err=0 lib=3000
run rl74_5      $(F frag) seed=603 rl=74.5 lib=3000
run rl99_5      $(F frag) seed=604 rl=99.5 min=100 lib=3000 pe=1
run lib0_5      $(F frag) seed=605 lib=0.5 truth=1
run lib0_4      $(F frag) seed=606 lib=0.4 "rerr=At least one read should be generated" "serr=At least one read should be generated"
run ss_neg0     $(F frag) seed=607 ss=-0 lib=3000
run ss_1_0      $(F frag) seed=608 ss=1.0 lib=3000 pe=1
run ss_0_5      $(F frag) seed=609 ss=0.5 lib=100 "rerr=strandSpecific must be 0, 1 or 2" "serr=strandSpecific must be 0, 1 or 2"
run shuffled    fasta=$I/shuf.fa expr=$I/shuf_shuffled.tsv seed=610 lib=5000 pe=1 truth=1
if [ -n "$G" ]; then
  Rscript -e "m <- Rsubread::scanFasta('$G', TRUE, quiet = TRUE); set.seed(5)
    writeLines(paste(m\$TranscriptID, round(rlnorm(nrow(m)), 4), sep = '\t'), '$O/g.tsv')" || exit 2
  run gencode_lib1 fasta=$G expr="$O/g.tsv" simplify=1 seed=611 lib=1 truth=1
fi
# simreads' own defaults equal simReads()'s: only the required options, vs the defaults case
"$here/diff_sim.sh" "$O/sim" defaults $(F frag) seed=612 > "$O/defaults.log"; cat "$O/defaults.log"
rm -f "$O"/sim/defaults.min_R?.fastq.gz "$O/sim/defaults.min.counts.tsv"
"$bin" sim --transcript-file "$I/frag.fa" --expression-levels "$I/frag.tsv" --output-prefix "$O/sim/defaults.min" --seed 612 \
  > "$O/sim/defaults.min.counts.tsv" 2> "$O/sim/defaults.min.log"; dst=$?
if [ $dst -eq 0 ] && grep -q '^PASS' "$O/defaults.log" && [ ! -e "$O/sim/defaults.min_R2.fastq.gz" ] \
   && cmp -s "$O/sim/defaults.min.counts.tsv" "$O/sim/defaults.ref.counts.tsv" \
   && cmp -s <(gunz "$O/sim/defaults.min_R1.fastq.gz") <(gunz "$O/sim/defaults.ref_R1.fastq.gz"); then
  echo "PASS  defaults_minimal  (only the required options give R's defaults)"; pass=$((pass+1))
else echo "FAIL  defaults_minimal"; fail=$((fail+1)); fi

echo "== H. error order (two problems: the one R reaches first must be reported)"
mf="Mean fragment length must be >= 1"; ssm="strandSpecific must be 0, 1 or 2"; zero="expression levels are all zero"
run ord_maxna_mean   $(F frag) seed=801 max=3e9 mean=0.5 lib=100 "rerr=$mf" "serr=$mf"
run ord_maxna_ss     $(F frag) seed=802 max=3e9 ss=3 lib=100 "rerr=$ssm" "serr=$ssm"
run ord_maxna_qpath  $(F frag) seed=803 max=3e9 qref=$I/missing.txt lib=100 "rerr=path\[1\]=.*missing.txt.*No such file" "serr=path\[1\]=.*missing.txt.*No such file"
run ord_maxna_rl150  $(F frag) seed=804 max=3e9 rl=150 min=150 lib=100 "rerr=neither 100-bp nor 75-bp" "serr=neither 100-bp nor 75-bp"
run ord_zero_lib0    fasta=$I/frag.fa expr=$I/frag_zero.tsv seed=805 lib=0 "rerr=$zero" "serr=$zero"
run ord_neg_rl0      fasta=$I/frag.fa expr=$I/frag_neg.tsv seed=806 rl=0 "rerr=Negative expression values" "serr=Negative expression values"
run ord_zero_dupname fasta=$I/dupname.fa expr=$I/frag_zero.tsv seed=807 lib=100 "rerr=$zero" "serr=$zero"
run ord_dupname_ss   fasta=$I/dupname.fa expr=$I/dupname.tsv seed=808 ss=3 lib=100 "rerr=duplicate sequence name" "serr=duplicate sequence name"
run ord_latin1_ss    $(F n_latin1_first) seed=809 ss=3 lib=100 "rerr=invalid multibyte string" "serr=invalid multibyte string"
run ord_ss_qpath     $(F frag) seed=810 ss=3 qref=$I/missing.txt lib=100 "rerr=$ssm" "serr=$ssm"
# the replicate-sequence warning comes before the quality file's errors (both lines must appear)
run ord_dupseq_q_warn $(F dupseq) seed=811 qref=$I/q_rl75_bom.txt lib=500 "rerr=there are 1 transcripts that have replicate" "serr=there are 1 transcripts that have replicate"
run ord_dupseq_q_err  $(F dupseq) seed=811 qref=$I/q_rl75_bom.txt lib=500 $(qlen 75)
run ord_dupseq_ok     $(F dupseq) seed=812 lib=3000 pe=1 truth=1
run q_directory       $(F frag) seed=813 qref=$I lib=2000 pe=1
# R's "invalid multibyte string" message, byte for byte (its byte budget and partial characters)
for c in n_latin1_long n_latin1_budget; do
  run "msg_$c" $(F $c) seed=814 lib=100 "rerr=invalid multibyte string" "serr=invalid multibyte string"
  # byte-wise (LC_ALL=C): the messages hold bytes that are not UTF-8
  r=$(LC_ALL=C grep -a -o "invalid multibyte string at '.*'" "$O/sim/msg_$c.ref.log" | head -1)
  if [ -n "$r" ] && LC_ALL=C grep -aqF -- "$r" "$O/sim/msg_$c.rs.log"; then echo "PASS  msg_bytes_$c  (same message bytes)"; pass=$((pass+1))
  else echo "FAIL  msg_bytes_$c  (R '$r', simreads '$(head -c 200 "$O/sim/msg_$c.rs.log")')"; fail=$((fail+1)); fi
done

echo "== I. paths and argument values (R's .check_and_NormPath(), as.numeric() and if())"
# the expression table is read (by the harness's read.delim()) before simReads() runs
run ord_expr_missing_lib0   fasta=$I/frag.fa expr=$I/nope.tsv seed=820 lib=0 "rerr=cannot open" "serr=cannot read expression file"
run ord_expr_missing_nofa   fasta=$I/nope.fa expr=$I/nope.tsv seed=821 lib=100 "rerr=cannot open" "serr=cannot read expression file"
run ord_expr_dir_lib0       fasta=$I/frag.fa expr=$I seed=822 lib=0 "rerr=cannot open" "serr=cannot read expression file"
# normalizePath(mustWork = TRUE) stops R before scanFasta() and before .simFragments()
run path_fasta_missing      fasta=$I/nope.fa expr=$I/frag.tsv seed=823 lib=100 'rerr=path\[1\]=".*/nope.fa": No such file or directory' 'serr=path\[1\]=".*/nope.fa": No such file or directory'
run path_fasta_notdir       fasta=$I/frag.fa/x.fa expr=$I/frag.tsv seed=824 lib=100 'rerr=path\[1\]=".*/x.fa": Not a directory' 'serr=path\[1\]=".*/x.fa": Not a directory'
run path_fasta_dotdot       fasta=$I/../in/./frag.fa expr=$I/frag.tsv seed=825 lib=2000 pe=1
# the C code prints the normalized (absolute, '..' resolved) quality path
cp "$I/q_rl75_one.txt" "$I/q_noperm.txt"; chmod 000 "$I/q_noperm.txt"
printf '\x1f\x8bABC\n' > "$I/q_gzbad.txt"
for q in q_noperm q_gzbad; do
  run "path_$q" $(F frag) seed=826 qref=$I/../in/$q.txt lib=100 "rerr=cannot open reference quality file '$(cd "$I" && pwd -P)/$q.txt'" "serr=cannot open reference quality file '$(cd "$I" && pwd -P)/$q.txt'"
done
# NA after as.integer(x + 0.5), NaN: R's if() stops with "missing value where TRUE/FALSE needed"
na="missing value where TRUE/FALSE needed"
run na_lib_inf     $(F frag) seed=827 lib=Inf "rerr=$na" "serr=$na \(library.size"
run na_lib_m3e9    $(F frag) seed=827 lib=-3e9 "rerr=$na" "serr=$na \(library.size"
run lib_neg        $(F frag) seed=827 lib=-5 "rerr=At least one read" "serr=At least one read"
run rl_neg         $(F frag) seed=827 rl=-1 lib=100 "rerr=read length must be between" "serr=read length must be between"
run na_rl_nan      $(F frag) seed=827 rl=NaN lib=100 "rerr=$na" "serr=$na \(read.length"
run na_rl_3e9      $(F frag) seed=827 rl=3e9 lib=100 "rerr=$na" "serr=$na \(read.length"
run ord_min_lt_rl_maxnan $(F frag) seed=828 min=50 max=NaN lib=100 "rerr=minimum fragment length cannot be lower" "serr=minimum fragment length cannot be lower"
run ord_maxnan_meannan   $(F frag) seed=828 max=NaN mean=NaN lib=100 "rerr=$na" "serr=$na \(fragment.length.min > fragment.length.max"
# as.numeric() takes these: Unicode white space after the number, hex, leading space
run num_unicode_space $(F frag) seed=829 lib=2000 "mean=180　" "sd=40 " "max=500 " pe=1
run num_hex           $(F frag) seed=830 lib=0x7d0 rl=0x4b min=0x4b sd=0x1.4p5
run num_long_decimal  $(F frag) seed=831 lib=3000 mean=589.62660889 sd=126.919041 max=2000 pe=1
# the reference reads the seed with as.integer(): truncation, exponents, hex, blank after it
for sd in 1.9 1e3 0x10 "7　"; do run "seed_$(printf %s "$sd" | tr -c 'A-Za-z0-9' _)" $(F frag) "seed=$sd" lib=500; done
run seed_na       $(F frag) seed=-2147483648.5 lib=500 "rerr=supplied seed is not a valid integer" "serr=supplied seed is not a valid integer"
run lib_intmin    $(F frag) seed=5 lib=-2147483648.5 "rerr=$na" "serr=$na \(library.size"
# a directory as the FASTA: fopen() opens it and reads nothing (no transcripts)
run fa_dir        fasta=$I expr=$I/frag.tsv seed=5 lib=100 "rerr=no positive probabilities" "serr=the FASTA file contains no transcripts"
# '~' in output.prefix: normalizePath() expands it (the files go to $HOME); R2 is created even
# when R1 cannot be
mkdir -p "$O/home"; rm -f "$O/home/"*
(cd "$O" && HOME="$O/home" Rscript -e "suppressPackageStartupMessages(library(Rsubread)); set.seed(3)
  invisible(simReads('$I/frag.fa', read.delim('$I/frag.tsv', header = FALSE)[[2]], '~/r', library.size = 500, paired.end = TRUE))" > "$O/home.ref.log" 2>&1)
(cd "$O" && HOME="$O/home" "$bin" sim --transcript-file "$I/frag.fa" --expression-levels "$I/frag.tsv" --output-prefix '~/s' \
  --seed 3 --library-size 500 --paired-end > /dev/null 2> "$O/home.rs.log")
if [ -s "$O/home/r_R2.fastq.gz" ] && cmp -s <(gzip -dc "$O/home/r_R1.fastq.gz") <(gzip -dc "$O/home/s_R1.fastq.gz") \
   && cmp -s <(gzip -dc "$O/home/r_R2.fastq.gz") <(gzip -dc "$O/home/s_R2.fastq.gz"); then
  echo "PASS  prefix_tilde  (both write \$HOME/<prefix>_R?.fastq.gz, identical)"; pass=$((pass+1))
else echo "FAIL  prefix_tilde  ($(ls "$O/home" | tr '\n' ' '))"; fail=$((fail+1)); fi
rm -f "$O/home/"*; mkdir "$O/home/r_R1.fastq.gz" "$O/home/s_R1.fastq.gz"
(cd "$O" && HOME="$O/home" Rscript -e "suppressPackageStartupMessages(library(Rsubread)); set.seed(3)
  invisible(simReads('$I/frag.fa', read.delim('$I/frag.tsv', header = FALSE)[[2]], '~/r', library.size = 500, paired.end = TRUE))" > "$O/home.ref.log" 2>&1)
(cd "$O" && HOME="$O/home" "$bin" sim --transcript-file "$I/frag.fa" --expression-levels "$I/frag.tsv" --output-prefix '~/s' \
  --seed 3 --library-size 500 --paired-end > /dev/null 2> "$O/home.rs.log")
if grep -q "Error: cannot create the output file." "$O/home.ref.log" && grep -q "Error: cannot create the output file." "$O/home.rs.log" \
   && [ -f "$O/home/r_R2.fastq.gz" ] && [ -f "$O/home/s_R2.fastq.gz" ]; then
  echo "PASS  out_r1_fails  (same message; both create R2)"; pass=$((pass+1))
else echo "FAIL  out_r1_fails  ($(ls "$O/home" | tr '\n' ' '); $(head -c 200 "$O/home.rs.log"))"; fail=$((fail+1)); fi
rm -rf "$O/home"
# scan: a directory (an empty summary), and the warning Rsubread prints after the
# line-width error when not quiet
if "$here/diff_scan.sh" "$O/scan" "$I" > "$O/scan_dir.log" 2>&1; then pass=$((pass+1)); echo "PASS  scan_dir"; else fail=$((fail+1)); echo "FAIL  scan_dir  ($(grep FAIL "$O/scan_dir.log" | head -2))"; fi
lw="$here/../data/edge/lw_after_seq.fa"
r=$(Rscript -e "suppressPackageStartupMessages(library(Rsubread)); try(scanFasta('$lw'), silent = TRUE)" 2>&1 | grep -E '^(Error:|Warning: )')
s=$("$bin" scan "$lw" 2>&1 >/dev/null | grep -E '^(Error:|Warning: )' | sed 's/ (Rsubread requires.*//')
if [ -n "$r" ] && [ "$r" = "$s" ]; then echo "PASS  scan_lw_warning  (same two lines)"; pass=$((pass+1))
else echo "FAIL  scan_lw_warning  (R '$r' simreads '$s')"; fail=$((fail+1)); fi
# paths that are not UTF-8: R's grepl() checks see nothing and nchar() stops R; glibc's
# decoder takes 5- and 6-byte forms and code points above U+10FFFF
cp "$I/frag.fa" "$I/"$'x\xe9\ty.fa'
run path_nonutf8_tab  fasta="$I/"$'x\xe9\ty.fa' expr=$I/frag.tsv seed=833 lib=100 "rerr=invalid multibyte string, element 1" "serr=invalid multibyte string, element 1"
for p in $'f\xf8\x88\x80\x80\x80' $'f\xf4\x90\x80\x80'; do
  cp "$I/frag.fa" "$I/$p.fa"
  run "path_glibc_$(printf %s "$p" | od -An -tx1 | tr -d ' \n')" fasta="$I/$p.fa" expr=$I/frag.tsv seed=834 lib=1000
done
# scanFasta() writes its summary to the working directory: a read-only one stops R
mkdir -p "$O/ro"; chmod 555 "$O/ro"
r=$(cd "$O/ro" && Rscript -e "suppressPackageStartupMessages(library(Rsubread)); set.seed(1)
  simReads('$I/frag.fa', read.delim('$I/frag.tsv', header = FALSE)[[2]], '$O/ro_r', library.size = 100)" 2>&1 | grep -c "cannot open the putput file")
s=$(cd "$O/ro" && "$bin" sim --transcript-file "$I/frag.fa" --expression-levels "$I/frag.tsv" --output-prefix "$O/ro_s" \
  --seed 1 --library-size 100 2>&1 >/dev/null | grep -c "cannot open the putput file")
chmod 755 "$O/ro"
if [ "$r" = 1 ] && [ "$s" = 1 ] && [ ! -e "$O/ro_r_R1.fastq.gz" ] && [ ! -e "$O/ro_s_R1.fastq.gz" ]; then
  echo "PASS  cwd_readonly  (both: cannot open the putput file, no reads)"; pass=$((pass+1))
else echo "FAIL  cwd_readonly  (R $r, simreads $s)"; fail=$((fail+1)); fi
# names type.convert() turns into numbers: R's checks before .C() come first; .C() then
# refuses NA (and NaN/Inf for doubles) in its 4th argument; otherwise R crashes in C
t40=ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
printf '>1\n%s\n' $t40 > "$I/num1.fa"; printf '1\t1\n' > "$I/num1.tsv"
printf '>NA\n%s\n' $t40 > "$I/numna.fa"; printf 'NA\t1\n' > "$I/numna.tsv"
printf '>1.5\n%s\n>Inf\n%s\n' $t40 $t40 > "$I/numinf.fa"; printf '1.5\t1\nInf\t1\n' > "$I/numinf.tsv"
small="seed=1 lib=10 rl=20 min=20 max=30 mean=25"
run num_names_q     $(F num1) $small sd=3 err=1 "rerr=neither 100-bp nor 75-bp" "serr=neither 100-bp nor 75-bp"
run num_names_nap   $(F num1) $small sd=0 err=0 "rerr=$nap" "serr=$nap"
run num_names_na    $(F numna) $small sd=3 err=0 "rerr=NAs in foreign function call \(arg 4\)" "serr=NAs in foreign function call \(arg 4\)"
run num_names_inf   $(F numinf) $small sd=3 err=0 "rerr=NA/NaN/Inf in foreign function call \(arg 4\)" "serr=NA/NaN/Inf in foreign function call \(arg 4\)"
run num_names_crash $(F num1) $small sd=3 err=0 "rerr=$crash|$assert" "serr=would read these transcript names as Integer"
# finite numeric names pass .C()'s 4th argument; the read positions (6th) then stop R
t30=ACGTACGTACGTACGTACGTACGTACGTAC
printf '>1\n%s\n>2\n%s%s\n' $t30 $t30 $t30 > "$I/num6.fa"; printf '1\t1\n2\t0\n' > "$I/num6.tsv"
run num_names_arg6  $(F num6) seed=1 lib=10 rl=20 min=31 max=36 mean=33 sd=5 err=0 "rerr=NAs in foreign function call \(arg 6\)" "serr=NAs in foreign function call \(arg 6\)"
# complex names: .C() says "complex NA/NaN/Inf"
printf '>1i\n%s\n>Inf+0i\n%s\n' $t40 $t40 > "$I/numcx.fa"; printf '1i\t1\nInf+0i\t1\n' > "$I/numcx.tsv"
run num_names_cplx  $(F numcx) $small sd=3 err=0 "rerr=: complex NA/NaN/Inf in foreign function call \(arg 4\)|^ *complex NA/NaN/Inf in foreign function call \(arg 4\)" "serr=^complex NA/NaN/Inf in foreign function call \(arg 4\)"
# read.delim() drops a UTF-8 byte-order mark at the start of the first name; Rsubread then
# cannot find that transcript and crashes
run n_bom             $(F n_bom) seed=832 lib=100 "rerr=$assert" "serr=byte-order mark"

echo "== G. gzip containers"
for f in gz_stored gz_sync gz_full gz_empty_first gz_empty_mid gz_empty_last gz_split_midline gz_header; do
  run "$f" fasta=$I/$f.fa.gz expr=$I/gz.tsv seed=7 lib=3000 pe=1 truth=1
done
# Rsubread crashes on these (R's log shows the crash; simreads refuses)
run gz_nonl    fasta=$I/gz_nonl.fa.gz expr=$I/gz.tsv seed=7 lib=100 "rerr=$crash" "serr=line width of the fasta file excessed"
run gz_garbage fasta=$I/gz_garbage.fa.gz expr=$I/gz.tsv seed=7 lib=100 "rerr=$crash" "serr=data after the end of a gzip member"
run gz_trunc   fasta=$I/gz_trunc.fa.gz expr=$I/gz.tsv seed=7 lib=100 "rerr=$crash" "serr=line width of the fasta file excessed"
# the empty-line merge corpus: every file R's scanFasta() reads, with levels from R
Rscript -e "
suppressPackageStartupMessages(library(Rsubread))
for (f in Sys.glob('$O/gzc/*.fa.gz')) for (s in c(FALSE, TRUE)) {
  m <- tryCatch(scanFasta(f, s, quiet = TRUE), error = function(e) NULL)
  if (is.null(m) || anyNA(m\$TranscriptID) || any(duplicated(m\$TranscriptID))) next
  set.seed(nchar(f) + s); v <- round(rlnorm(nrow(m), 0, 1), 3); v[sample.int(nrow(m), nrow(m) %/% 4)] <- 0
  writeLines(paste(m\$TranscriptID, v, sep = '\t'), sub('[.]fa[.]gz\$', if (s) '.s.tsv' else '.p.tsv', f))
}" > /dev/null 2>&1 || exit 2
k=0
for t in "$O"/gzc/*.tsv; do
  f="${t%.?.tsv}.fa.gz"; b="$(basename "$t" .tsv)"; s=0; case $t in *.s.tsv) s=1;; esac
  k=$((k + 1))
  run "gzc_$b" fasta="$f" expr="$t" simplify=$s seed=$k lib=2000 pe=$((k % 2)) truth=$(((k / 2) % 2)) ss=$((k % 3))
done

echo "compat: $pass passed, $fail failed"
[ $fail -eq 0 ]
