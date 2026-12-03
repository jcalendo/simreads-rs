#!/usr/bin/env bash
# Differential test for `simreads scan` against Rsubread's own summary routine.
# Usage: diff_scan.sh OUTDIR FASTA [FASTA...]
# For each FASTA and simplify in {0,1}: identical bytes on success; both fail on error.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
bin="${SIMREADS:-$here/../../target/release/simreads}"
out="$1"; shift
mkdir -p "$out"
pass=0; fail=0
for fa in "$@"; do
  for simp in 0 1; do
    tag="$(basename "$fa").s$simp"
    rm -f "$out/$tag.ref.faSummary" "$out/$tag.rs.tsv"
    Rscript "$here/ref_scan.R" "$fa" "$simp" "$out/$tag.ref" > "$out/$tag.ref.log" 2>&1
    flag=""; [ "$simp" = 1 ] && flag="--simplify-transcript-names"
    "$bin" scan $flag --quiet -o "$out/$tag.rs.tsv" "$fa" > "$out/$tag.rs.log" 2>&1; rs_status=$?
    if [ -f "$out/$tag.ref.faSummary" ]; then
      if [ $rs_status -eq 0 ] && cmp -s "$out/$tag.ref.faSummary" "$out/$tag.rs.tsv"; then
        echo "PASS  $tag  (identical, $(($(wc -l < "$out/$tag.rs.tsv")-1)) transcripts)"; pass=$((pass+1))
      else
        echo "FAIL  $tag  (reference succeeded; simreads status=$rs_status)"; fail=$((fail+1))
      fi
    else
      if [ $rs_status -ne 0 ]; then
        echo "PASS  $tag  (both error: ref='$(grep -m1 -i error "$out/$tag.ref.log" | tr -d '\n')' rs='$(head -c 120 "$out/$tag.rs.log" | tr -d '\n')')"; pass=$((pass+1))
      else
        echo "FAIL  $tag  (reference errored, simreads succeeded)"; fail=$((fail+1))
      fi
    fi
    grep -h "NOTE" "$out/$tag.ref.log" 2>/dev/null
  done
done
echo "scan: $pass passed, $fail failed"
[ $fail -eq 0 ]
