#!/usr/bin/env bash
# Differential test for `simreads scan` against Rsubread's own summary routine.
# Usage: diff_scan.sh OUTDIR FASTA [FASTA...]
# For each FASTA and simplify in {0,1}: identical bytes on success; if both fail, simreads
# must print R's error line. A NOTE from ref_scan.R (scanFasta() disagreeing with the raw
# summary file) fails the case.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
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
    ok=0
    if [ -f "$out/$tag.ref.faSummary" ]; then
      if [ $rs_status -eq 0 ] && cmp -s "$out/$tag.ref.faSummary" "$out/$tag.rs.tsv"; then
        ok=1; msg="identical, $(($(wc -l < "$out/$tag.rs.tsv")-1)) transcripts"
      else
        msg="reference succeeded; simreads status=$rs_status"
      fi
    elif [ $rs_status -eq 0 ]; then
      msg="reference errored, simreads succeeded"
    else
      # Both failed: simreads must give R's message (its first "Error" line, verbatim).
      rline="$(grep -m1 '^Error' "$out/$tag.ref.log")"
      if [ -n "$rline" ] && grep -qF -- "$rline" "$out/$tag.rs.log"; then
        ok=1; msg="both error: '$rline'"
      else
        msg="both error, for different reasons: ref='${rline:-(no Error line)}' rs='$(head -c 120 "$out/$tag.rs.log" | tr '\n' ' ')'"
      fi
    fi
    # ref_scan.R's NOTE: scanFasta() itself disagrees with the raw summary file
    if grep -q "NOTE" "$out/$tag.ref.log" 2>/dev/null; then ok=0; msg="$msg; $(grep -h -m1 NOTE "$out/$tag.ref.log")"; fi
    if [ $ok = 1 ]; then echo "PASS  $tag  ($msg)"; pass=$((pass+1)); else echo "FAIL  $tag  ($msg)"; fail=$((fail+1)); fi
  done
done
echo "scan: $pass passed, $fail failed"
[ $fail -eq 0 ]
