#!/bin/bash
# Extra checks beyond the documented suite (gaps found while planning the macOS run).
# Usage: run_extras.sh OUTDIR YEAST_FASTA
set -u
V="$(cd "$(dirname "$0")" && pwd)"; R="$(cd "$V/../.." && pwd)"; bin="${SIMREADS:-$R/target/release/simreads}"
O="$1"; Y="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"; mkdir -p "$O"; O="$(cd "$O" && pwd)"; cd "$O" || exit 1
export LANG=en_US.UTF-8
here=$V; . "$V/preflight.sh"
pass=0; fail=0
ok()  { echo "PASS  $*"; pass=$((pass+1)); }
bad() { echo "FAIL  $*"; fail=$((fail+1)); }
run() { if /bin/bash "$V/diff_sim.sh" "$O/sim" "$@"; then pass=$((pass+1)); else fail=$((fail+1)); fi; }
md5f() { md5sum | cut -c1-32; }
fa=$R/tests/data/edge/basic.fa

# expression tables
Rscript -e "m <- Rsubread::scanFasta('$fa', FALSE, quiet=TRUE)
v <- c(1, 2.5, 0, 4, 0.125, 10, 3, 1, 0.5, 7, 2, 1)
write.table(data.frame(m\$TranscriptID, v), 'e.tsv', sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
y <- Rsubread::scanFasta('$Y', TRUE, quiet=TRUE); set.seed(99); n <- nrow(y)
w <- rlnorm(n, 0, 2); w[y\$Length < 600] <- 0
writeLines(paste(y\$TranscriptID, sprintf('%.17g', w), sep='\t'), 'y.tsv')" || exit 1

echo "== A. thread / compression determinism (multi-chunk output, vs R)"
/bin/bash "$V/diff_sim.sh" "$O/det" ref fasta=$fa expr=e.tsv seed=22 lib=200000 pe=1 > det_ref.log; cat det_ref.log
refmd5=$(gzip -dc det/ref.ref_R1.fastq.gz det/ref.ref_R2.fastq.gz | md5f)
for cfg in "1 6" "2 6" "3 6" "16 6" "64 6" "6 1" "6 5" "6 9" "1 1" "6 nc" "1 nc"; do
  set -- $cfg; th=$1; lv=$2; p="det/t${th}_l$lv"; rm -f "$p"_R?.fastq*
  opt=(--threads "$th"); [ "$lv" = nc ] && opt+=(--no-compress) || opt+=(--compression-level "$lv")
  "$bin" sim --transcript-file $fa --expression-levels e.tsv --output-prefix "$p" --seed 22 --library-size 200000 --paired-end "${opt[@]}" > "$p.counts" 2>/dev/null
  if [ "$lv" = nc ]; then m=$(cat "$p"_R1.fastq "$p"_R2.fastq | md5f); else m=$(gzip -dc "$p"_R1.fastq.gz "$p"_R2.fastq.gz | md5f); fi
  [ "$m" = "$refmd5" ] && ok "det threads=$th level=$lv" || bad "det threads=$th level=$lv ($m != $refmd5)"
done

echo "== B. read lengths > 100 (custom quality references; yeast, simplified names)"
# quality strings of length L: join two 100bp reference lines and cut to L (all chars are valid Phred)
q100=$R/assets/qualf/ref-quality-strings-20k-100bp-ERR2_70-SRR3045231.txt
for L in 101 150 248 249 250; do
  paste -d '\0' <(head -4000 $q100) <(sed -n '4001,8000p' $q100) <(sed -n '8001,12000p' $q100) | cut -c1-$L | head -3000 > q$L.txt
done
YE="fasta=$Y expr=$O/y.tsv simplify=1"
run rl101_q   $YE seed=101 rl=101 min=101 max=600 mean=250 sd=60 qref=$O/q101.txt lib=20000 pe=1 truth=1
run rl150_q   $YE seed=150 rl=150 min=150 max=600 mean=300 sd=60 qref=$O/q150.txt lib=20000 pe=1 ss=2
# fgets(buf, 250) returns at most 249 bytes, so 248 bp is the longest usable quality reference
run rl248_q   $YE seed=248 rl=248 min=248 max=800 mean=400 sd=80 qref=$O/q248.txt lib=20000 pe=1
# a 249-byte string fills fgets's buffer, so upstream sees a 249-byte string without its newline and
# then an empty one: Rsubread reports the length error, simreads the missing newline
run rl249_q   $YE seed=249 rl=249 min=249 max=800 mean=400 sd=80 qref=$O/q249.txt lib=2000 "rerr=quality strings must be 249-byte long" "serr=quality strings must be 249-byte long"
run rl250_q   $YE seed=250 rl=250 min=250 max=800 mean=400 sd=80 qref=$O/q250.txt lib=20000 "rerr=quality strings must be 250-byte long" "serr=quality strings must be 250-byte long"
run rl250_noerr $YE seed=251 rl=250 min=250 max=800 mean=400 sd=80 err=0 lib=20000 pe=1 truth=1
run rl150_noq $YE seed=152 rl=150 min=150 max=600 mean=300 sd=60 lib=100 "rerr=neither 100-bp nor 75-bp long" "serr=neither 100-bp nor 75-bp long"

# quality bytes >= 0x80 (signed-char control on x86_64; diverges on Linux aarch64 if gap #22 is real)
python3 -c "
import random; random.seed(7)
with open('qhigh.txt','wb') as f:
    for i in range(500): f.write(bytes(random.choice(list(range(35,75))+list(range(0x80,0x100))) for _ in range(50))+b'\n')"
run rl50_qhigh fasta=$fa expr=$O/e.tsv seed=7 rl=50 qref=$O/qhigh.txt lib=5000 pe=1 truth=1

echo "== C. extreme seeds"
for s in 0 2147483647 -2147483647; do run "seed_$s" fasta=$fa expr=$O/e.tsv seed=$s lib=3000 pe=1 truth=1; done
for s in -2147483648 2147483648; do
  run "seed_$s" fasta=$fa expr=$O/e.tsv seed=$s lib=3000 pe=1 truth=1 "rerr=supplied seed is not a valid integer" "serr=supplied seed is not a valid integer"
done

echo "== D. expression-table interface (simreads' own TSV format; README, docs/FIDELITY.md section 5)"
# Rsubread takes a vector, so these rules belong to simreads. Each malformed table must fail with its message.
head -3 e.tsv > missing.tsv
{ cat e.tsv; head -1 e.tsv | awk -F'\t' '{print $1"\t99"}'; } > dup.tsv
{ cat e.tsv; printf 'not_a_transcript\t1\n'; } > unknown.tsv
{ head -2 e.tsv; sed -n 3p e.tsv | cut -f1; tail -n +4 e.tsv; } > onecol.tsv
{ head -2 e.tsv; sed -n 3p e.tsv | awk '{print $0"\t5"}'; tail -n +4 e.tsv; } > threecol.tsv
{ head -2 e.tsv; printf 'tx\rX\t1\n'; tail -n +3 e.tsv; } > crinside.tsv
{ printf 'TranscriptID\tlevel\n'; cat e.tsv; } > header.tsv
awk -F'\t' '{print $1"\t0"}' e.tsv > zeros.tsv
expect_fail() { # tag pattern
  rm -f "x_$1"_R?.fastq*
  "$bin" sim --transcript-file $fa --expression-levels $1.tsv --output-prefix "x_$1" --seed 1 --library-size 100 >/dev/null 2> "x_$1.err"; st=$?
  if [ $st -ne 0 ] && grep -Eq -- "$2" "x_$1.err"; then ok "expr_$1 refused"; else bad "expr_$1 (exit $st: $(head -c 160 x_$1.err | tr '\n' ' '))"; fi
}
expect_fail missing  "transcript\(s\) have no expression level"
expect_fail dup      "is listed more than once"
expect_fail unknown  "line 13: transcript 'not_a_transcript' is not in the FASTA file"
expect_fail onecol   "line 3: expected 'TranscriptID<TAB>level'"
expect_fail threecol "line 3: more than two columns"
expect_fail crinside "line 3: carriage return inside a line"
# a header row is skipped: same reads as without it
rm -f x_e_R?.fastq* x_header_R?.fastq*; hst=0
for t in e header; do "$bin" sim --transcript-file $fa --expression-levels $t.tsv --output-prefix "x_$t" --seed 1 --library-size 100 >/dev/null 2> "x_$t.err" || hst=1; done
if [ $hst -eq 0 ] && [ -f x_e_R1.fastq.gz ] && [ -f x_header_R1.fastq.gz ] && [ "$(gzip -dc x_e_R1.fastq.gz | md5f)" = "$(gzip -dc x_header_R1.fastq.gz | md5f)" ]; then
  ok "expr_header skipped"; else bad "expr_header refused or changes the output ($(head -c 160 x_header.err | tr '\n' ' '))"; fi
# legacy = TRUE is not implemented: it must be refused, not ignored
rm -f x_legacy_R?.fastq*
"$bin" sim --transcript-file $fa --expression-levels e.tsv --output-prefix x_legacy --seed 1 --library-size 100 --legacy >/dev/null 2> x_legacy.err; st=$?
if [ $st -ne 0 ] && [ ! -f x_legacy_R1.fastq.gz ] && grep -q "legacy = TRUE" x_legacy.err; then ok "legacy refused"; else bad "legacy (exit $st: $(head -c 160 x_legacy.err))"; fi
# all-zero expression: compare with R (both must error or match)
run expr_all_zero fasta=$fa expr=$O/zeros.tsv seed=3 lib=100 "rerr=expression levels are all zero" "serr=expression levels are all zero"

echo "== E. scan to stdout equals scan -o"
"$bin" scan --quiet -o scan_file.tsv "$Y" && "$bin" scan --quiet "$Y" > scan_stdout.tsv 2>/dev/null
cmp -s scan_file.tsv scan_stdout.tsv && ok "scan stdout == -o" || bad "scan stdout != -o"

echo "== F. uncompressed large FASTA (yeast, gunzipped)"
gzip -dc "$Y" > yeast.fa
run yeast_plain_fa "fasta=$O/yeast.fa" expr=$O/y.tsv simplify=1 seed=77 lib=200000 pe=1 ss=1

echo "extras: $pass passed, $fail failed"
[ $fail -eq 0 ]
