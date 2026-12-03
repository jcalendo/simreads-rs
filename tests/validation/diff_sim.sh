#!/usr/bin/env bash
# Differential test of `simreads sim` against `set.seed(S); Rsubread::simReads(...)`.
# Usage: diff_sim.sh OUTDIR TAG key=value ...   (keys as in ref_sim.R)
# Compares decompressed R1/R2 FASTQ byte-for-byte and the per-transcript table.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
bin="${SIMREADS:-$here/../../target/release/simreads}"
out="$1"; tag="$2"; shift 2
mkdir -p "$out"
declare -A a=( [lib]=100000 [rl]=75 [truth]=0 [err]=1 [qref]="" [pe]=0 [min]=75 [max]=500 [mean]=180 [sd]=40 [simplify]=0 [ss]=0 )
for kv in "$@"; do a[${kv%%=*}]="${kv#*=}"; done
ref="$out/$tag.ref"; rs="$out/$tag.rs"
rm -f "$ref"_R?.fastq.gz "$rs"_R?.fastq.gz "$ref.counts.tsv" "$rs.counts.tsv"
args=(); for k in "${!a[@]}"; do args+=("$k=${a[$k]}"); done
t0=$(date +%s.%N)
Rscript "$here/ref_sim.R" "${args[@]}" "prefix=$ref" > "$ref.log" 2>&1; rstat=$?
t1=$(date +%s.%N)
flags=()
[ "${a[truth]}" = 1 ] && flags+=(--truth-in-read-names)
[ "${a[err]}" = 0 ] && flags+=(--no-sequencing-error)
[ -n "${a[qref]}" ] && flags+=(--quality-reference "${a[qref]}")
[ "${a[pe]}" = 1 ] && flags+=(--paired-end)
[ "${a[simplify]}" = 1 ] && flags+=(--simplify-transcript-names)
"$bin" sim --transcript-file "${a[fasta]}" --expression-levels "${a[expr]}" --output-prefix "$rs" \
  --seed "${a[seed]}" --library-size "${a[lib]}" --read-length "${a[rl]}" \
  --fragment-length-min "${a[min]}" --fragment-length-max "${a[max]}" \
  --fragment-length-mean "${a[mean]}" --fragment-length-sd "${a[sd]}" \
  --strand-specific "${a[ss]}" "${flags[@]}" > "$rs.counts.tsv" 2> "$rs.log"; sstat=$?
t2=$(date +%s.%N)
times=$(printf "R %.1fs, rust %.1fs" "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)")
if [ $rstat -ne 0 ] || [ ! -f "${ref}_R1.fastq.gz" ]; then
  if [ $sstat -ne 0 ]; then echo "PASS  $tag  (both error) R: $(grep -m1 -i error "$ref.log")  rust: $(head -c 150 "$rs.log")"; exit 0; fi
  echo "FAIL  $tag  (R failed: $(grep -m1 -i error "$ref.log"); simreads succeeded)"; exit 1
fi
if [ $sstat -ne 0 ]; then echo "FAIL  $tag  (simreads failed: $(head -c 300 "$rs.log"))"; exit 1; fi
ok=1
for r in R1 R2; do
  [ -f "${ref}_$r.fastq.gz" ] || continue
  if ! cmp -s <(zcat "${ref}_$r.fastq.gz") <(zcat "${rs}_$r.fastq.gz"); then
    ok=0; echo "  $r differs: $(cmp <(zcat "${ref}_$r.fastq.gz") <(zcat "${rs}_$r.fastq.gz") 2>&1 | head -1)"
  fi
done
[ -f "${ref}_R2.fastq.gz" ] || [ ! -f "${rs}_R2.fastq.gz" ] || { ok=0; echo "  unexpected R2"; }
cmp -s "$ref.counts.tsv" "$rs.counts.tsv" || { ok=0; echo "  counts table differs"; }
nreads=$(( $(zcat "${rs}_R1.fastq.gz" | wc -l) / 4 ))
if [ $ok = 1 ]; then echo "PASS  $tag  ($nreads reads identical; $times)"; else echo "FAIL  $tag  ($times)"; exit 1; fi
