#!/usr/bin/env bash
# Differential test of `simreads sim` against `set.seed(S); Rsubread::simReads(...)`.
# Usage: diff_sim.sh OUTDIR TAG key=value ...   (keys as in ref_sim.R)
# Compares decompressed R1/R2 FASTQ byte-for-byte and the per-transcript table.
# Portable to bash 3.2 and BSD userland (macOS). Exit 0 = PASS, 1 = FAIL, 2 = cannot run.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
out="$1"; tag="$2"; shift 2
mkdir -p "$out"
keys="lib rl truth err qref pe min max mean sd simplify ss fasta expr seed"
v_lib=100000; v_rl=75; v_truth=0; v_err=1; v_qref=""; v_pe=0; v_min=75; v_max=500; v_mean=180; v_sd=40
v_simplify=0; v_ss=0; v_fasta=""; v_expr=""; v_seed=""
for kv in "$@"; do
  k="${kv%%=*}"
  case " $keys " in *" $k "*) ;; *) echo "FAIL  $tag  (unknown key '$k')"; exit 1;; esac
  printf -v "v_$k" '%s' "${kv#*=}"
done
# Required keys: without them both sides fail and the case would pass vacuously.
for k in fasta expr seed; do eval "[ -n \"\$v_$k\" ]" || { echo "diff_sim.sh: $tag: missing required key '$k'" >&2; exit 2; }; done
case "$tag" in *" "*|*=*) echo "diff_sim.sh: malformed tag '$tag' (arguments not split?)" >&2; exit 2;; esac
ref="$out/$tag.ref"; rs="$out/$tag.rs"
rm -f "$ref"_R?.fastq.gz "$rs"_R?.fastq.gz "$ref.counts.tsv" "$rs.counts.tsv" "$ref"_R?.fq "$rs"_R?.fq
args=(); for k in $keys; do eval "args+=(\"$k=\$v_$k\")"; done
now() { date +%s.%N 2>/dev/null | grep -v N || date +%s; }
t0=$(now)
Rscript "$here/ref_sim.R" "${args[@]}" "prefix=$ref" > "$ref.log" 2>&1; rstat=$?
t1=$(now)
flags=()
[ "$v_truth" = 1 ] && flags+=(--truth-in-read-names)
[ "$v_err" = 0 ] && flags+=(--no-sequencing-error)
[ -n "$v_qref" ] && flags+=(--quality-reference "$v_qref")
[ "$v_pe" = 1 ] && flags+=(--paired-end)
[ "$v_simplify" = 1 ] && flags+=(--simplify-transcript-names)
"$bin" sim --transcript-file "$v_fasta" --expression-levels "$v_expr" --output-prefix "$rs" \
  --seed "$v_seed" --library-size "$v_lib" --read-length "$v_rl" \
  --fragment-length-min "$v_min" --fragment-length-max "$v_max" \
  --fragment-length-mean "$v_mean" --fragment-length-sd "$v_sd" \
  --strand-specific "$v_ss" ${flags[@]+"${flags[@]}"} > "$rs.counts.tsv" 2> "$rs.log"; sstat=$?
t2=$(now)
times=$(printf "R %.1fs, rust %.1fs" "$(echo "$t1 - $t0" | bc)" "$(echo "$t2 - $t1" | bc)")
if [ $rstat -ne 0 ] || [ ! -f "${ref}_R1.fastq.gz" ]; then
  if [ $sstat -ne 0 ]; then echo "PASS  $tag  (both error) R: $(grep -m1 -i error "$ref.log")  rust: $(head -c 150 "$rs.log")"; exit 0; fi
  echo "FAIL  $tag  (R failed: $(grep -m1 -i error "$ref.log"); simreads succeeded)"; exit 1
fi
if [ $sstat -ne 0 ]; then echo "FAIL  $tag  (simreads failed: $(head -c 300 "$rs.log"))"; exit 1; fi
ok=1
for r in R1 R2; do
  [ -f "${ref}_$r.fastq.gz" ] || continue
  # Decompress to files and check each step: a failed decompression must never compare equal.
  if ! gunz "${ref}_$r.fastq.gz" > "${ref}_$r.fq"; then ok=0; echo "  $r: cannot decompress R output"; continue; fi
  if [ ! -f "${rs}_$r.fastq.gz" ]; then ok=0; echo "  $r: missing from simreads"; continue; fi
  if ! gunz "${rs}_$r.fastq.gz" > "${rs}_$r.fq"; then ok=0; echo "  $r: cannot decompress simreads output"; continue; fi
  if ! cmp -s "${ref}_$r.fq" "${rs}_$r.fq"; then
    ok=0; echo "  $r differs: $(cmp "${ref}_$r.fq" "${rs}_$r.fq" 2>&1 | head -1)"
  fi
done
[ -f "${ref}_R2.fastq.gz" ] || [ ! -f "${rs}_R2.fastq.gz" ] || { ok=0; echo "  unexpected R2"; }
cmp -s "$ref.counts.tsv" "$rs.counts.tsv" || { ok=0; echo "  counts table differs"; }
nreads=$(( $(wc -l < "${rs}_R1.fq" 2>/dev/null || echo 0) / 4 ))
md5s=""
for f in "${rs}"_R1.fq "${rs}"_R2.fq; do [ -f "$f" ] && md5s="$md5s $(basename "$f")=$( (md5sum < "$f" 2>/dev/null || md5 -q < "$f") | cut -c1-32)"; done
rm -f "$ref"_R?.fq "$rs"_R?.fq
if [ $ok = 1 ]; then echo "PASS  $tag  ($nreads reads identical; $times;$md5s)"; else echo "FAIL  $tag  ($times)"; exit 1; fi
