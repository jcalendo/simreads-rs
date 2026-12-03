#!/usr/bin/env bash
# Fast equivalence oracle for performance work: the current build must produce exactly
# the same bytes as a baseline revision on a fixed case matrix.
# Usage: golden.sh OUTDIR [BASE_REV=HEAD] [YEAST_FASTA] [GENCODE_FASTA]
# Compares, per case: decompressed R1/R2, stdout (per-transcript table), stderr, exit status.
# The baseline is built in a temporary git worktree. R is not needed: run the R differential
# (run_sim_grid.sh, run_real.sh) separately; this script ties every change to the last
# R-validated revision. Exit 0 = all identical. Portable to bash 3.2 / macOS.
set -u
here="$(cd "$(dirname "$0")" && pwd)"; root="$(cd "$here/../.." && pwd)"
O="$1"; base="${2:-HEAD}"; Y="${3:-$root/bench-data/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz}"
G="${4:-$root/bench-data/gencode.v50.transcripts.fa.gz}"
mkdir -p "$O"; O="$(cd "$O" && pwd)"
new="$root/target/release/simreads"
[ -x "$new" ] || { echo "build first: cargo build --release" >&2; exit 2; }
rev=$(git -C "$root" rev-parse --short "$base") || exit 2
old="$O/simreads-$rev"
if [ ! -x "$old" ]; then
  wt="$O/wt-$rev"; rm -rf "$wt"; git -C "$root" worktree add -q --detach "$wt" "$rev" || exit 2
  (cd "$wt" && CARGO_TARGET_DIR="$O/target-base" cargo build --release -q) || { git -C "$root" worktree remove --force "$wt"; exit 2; }
  cp "$O/target-base/release/simreads" "$old"; git -C "$root" worktree remove --force "$wt"
fi
md5() { (md5sum 2>/dev/null || md5 -q) | cut -c1-32; }
fa="$root/tests/data/edge/basic.fa"
# expression tables (no R needed: names straight from `simreads scan`)
mkexpr() { "$new" scan --quiet $2 "$1" 2>/dev/null | awk -F'\t' -v s="$3" 'NR>1{srand(s+NR); v=(NR%3==0)?0:exp(4*rand()-2); printf "%s\t%.17g\n",$1,v}'; }
mkexpr "$fa" "" 1 > "$O/e.tsv"
[ -f "$Y" ] && mkexpr "$Y" --simplify-transcript-names 2 > "$O/y.tsv"
[ -f "$G" ] && mkexpr "$G" --simplify-transcript-names 3 > "$O/g.tsv"
head -3000 "$root/assets/qualf/ref-quality-strings-20k-75bp-ERR1_59-SRR3649332.txt" | cut -c1-50 > "$O/q50.txt"
python3 -I -c "
import random; random.seed(7)
with open('$O/qhigh.txt','wb') as f:
    for i in range(500): f.write(bytes(random.choice(list(range(35,75))+list(range(0x80,0x100))) for _ in range(50))+b'\n')"
pass=0; fail=0; told=0; tnew=0
now() { python3 -I -c 'import time; print(time.time())'; }
# run TAG BINARY_ARGS... : same args for both binaries
run() {
  local tag=$1; shift; local r=() md=()
  for which in old new; do
    local b; [ $which = old ] && b="$old" || b="$new"
    local p="$O/c/$tag.$which"; mkdir -p "$O/c"; rm -f "$p"_R?.fastq*
    local t0; t0=$(now)
    "$b" sim --output-prefix "$p" "$@" > "$p.out" 2> "$p.err"; local st=$?
    local t1; t1=$(now)
    local h="st=$st out=$(md5 < "$p.out") err=$(sed "s|$p|PREFIX|g" "$p.err" | md5)"
    for m in R1 R2; do
      if [ -f "${p}_$m.fastq.gz" ]; then h="$h $m=$(gzip -dc "${p}_$m.fastq.gz" | md5)"
      elif [ -f "${p}_$m.fastq" ]; then h="$h $m=$(md5 < "${p}_$m.fastq")"; fi
    done
    r+=("$h"); md+=("$(echo "$t1 - $t0" | bc)")
    rm -f "$p"_R?.fastq*
  done
  told=$(echo "$told + ${md[0]}" | bc); tnew=$(echo "$tnew + ${md[1]}" | bc)
  if [ "${r[0]}" = "${r[1]}" ]; then pass=$((pass+1)); printf 'SAME  %-28s old %6.2fs new %6.2fs  %s\n' "$tag" "${md[0]}" "${md[1]}" "${r[1]}"
  else fail=$((fail+1)); printf 'DIFF  %-28s\n   old: %s\n   new: %s\n' "$tag" "${r[0]}" "${r[1]}"; fi
}
scanrun() {
  local tag=$1; shift; local a b
  a=$("$old" scan --quiet "$@" 2>&1; echo "st=$?"); b=$("$new" scan --quiet "$@" 2>&1; echo "st=$?")
  if [ "$a" = "$b" ]; then pass=$((pass+1)); else fail=$((fail+1)); echo "DIFF  scan $tag"; fi
}
E=(--transcript-file "$fa" --expression-levels "$O/e.tsv")
for seed in 1 -7; do for ss in 0 1 2; do
  run "basic_s${seed}_ss${ss}_se" "${E[@]}" --seed $seed --strand-specific $ss --library-size 5000
  run "basic_s${seed}_ss${ss}_pe_truth" "${E[@]}" --seed $seed --strand-specific $ss --library-size 5000 --paired-end --truth-in-read-names
done; done
run basic_noerr      "${E[@]}" --seed 5 --library-size 5000 --paired-end --no-sequencing-error --truth-in-read-names
run basic_rl100      "${E[@]}" --seed 7 --library-size 5000 --read-length 100 --fragment-length-min 100 --paired-end
run basic_q50        "${E[@]}" --seed 8 --library-size 5000 --read-length 50 --quality-reference "$O/q50.txt" --paired-end
run basic_qhigh      "${E[@]}" --seed 9 --library-size 5000 --read-length 50 --quality-reference "$O/qhigh.txt" --truth-in-read-names
run basic_fragwide   "${E[@]}" --seed 14 --library-size 5000 --fragment-length-min 30 --fragment-length-max 2000 --fragment-length-mean 300 --fragment-length-sd 200 --read-length 30 --no-sequencing-error --paired-end --truth-in-read-names
run basic_shape_lt1  "${E[@]}" --seed 15 --library-size 5000 --fragment-length-sd 400 --fragment-length-max 1000
run basic_big_nc     "${E[@]}" --seed 22 --library-size 200000 --paired-end --no-compress
run basic_big_t1     "${E[@]}" --seed 22 --library-size 200000 --paired-end --threads 1 --compression-level 1
run basic_gz   --transcript-file "$root/tests/data/edge/basic.fa.gz" --expression-levels "$O/e.tsv" --seed 20 --library-size 3000 --truth-in-read-names
run basic_bgz  --transcript-file "$root/tests/data/edge/basic.bgzip.fa.gz" --expression-levels "$O/e.tsv" --seed 21 --library-size 3000
run err_rl     "${E[@]}" --seed 23 --read-length 80 --library-size 100
run err_lib0   "${E[@]}" --seed 26 --library-size 0
if [ -f "$Y" ]; then
  YE=(--transcript-file "$Y" --expression-levels "$O/y.tsv" --simplify-transcript-names)
  run yeast_pe_1M    "${YE[@]}" --seed 1 --library-size 1000000 --paired-end --truth-in-read-names
  run yeast_se_ss2   "${YE[@]}" --seed 2 --library-size 500000 --strand-specific 2 --read-length 100 --fragment-length-min 100
  run yeast_pe_noerr "${YE[@]}" --seed 3 --library-size 300000 --paired-end --no-sequencing-error --fragment-length-min 50 --fragment-length-mean 250 --fragment-length-sd 80 --read-length 50
  gzip -dc "$Y" > "$O/yeast.fa"
  run yeast_plain_fa --transcript-file "$O/yeast.fa" --expression-levels "$O/y.tsv" --simplify-transcript-names --seed 4 --library-size 300000 --paired-end
  scanrun yeast "$Y"; scanrun yeast_s --simplify-transcript-names "$Y"
fi
if [ -f "$G" ] && [ "${GOLDEN_SKIP_GENCODE:-0}" != 1 ]; then
  run gencode_pe_1M --transcript-file "$G" --expression-levels "$O/g.tsv" --simplify-transcript-names --seed 8 --library-size 1000000 --paired-end
  scanrun gencode "$G"
fi
for f in "$root"/tests/data/edge/*.fa*; do scanrun "$(basename "$f")" "$f"; scanrun "$(basename "$f").s" --simplify-transcript-names "$f"; done
printf 'golden vs %s: %d identical, %d differ; sim time old %.1fs new %.1fs\n' "$rev" $pass $fail "$told" "$tnew"
[ $fail -eq 0 ]
