#!/usr/bin/env bash
# Differential test for `simreads scan` against Rsubread's own summary routine.
# Usage: diff_scan.sh OUTDIR FASTA [FASTA...]
# For each FASTA and simplify in {0,1}: identical bytes on success; if both fail, simreads
# must print Rsubread's message lines, in order. A NOTE from ref_scan.R (scanFasta() disagreeing with the raw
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
      # Both failed: simreads must print every message line of Rsubread's ("Error...",
      # "ERR ...", "Warning: ..."), in the same order, each verbatim (simreads may add to a line).
      rlines="$(LC_ALL=C grep -aE '^(Error|ERR |Warning: )' "$out/$tag.ref.log")"
      slines="$(LC_ALL=C grep -aE '^(Error|ERR |Warning: )' "$out/$tag.rs.log")"
      rline="$(printf '%s\n' "$rlines" | head -1)"
      same=1
      [ -n "$rlines" ] && [ "$(printf '%s\n' "$rlines" | wc -l)" = "$(printf '%s\n' "$slines" | wc -l)" ] || same=0
      if [ $same = 1 ]; then
        while IFS= read -r a && IFS= read -r b <&3; do
          case "$b" in "$a"*) ;; *) same=0;; esac
        done < <(printf '%s\n' "$rlines") 3< <(printf '%s\n' "$slines")
      fi
      if [ $same = 1 ]; then
        ok=1; msg="both error: '$rline' ($(printf '%s\n' "$rlines" | wc -l) message lines)"
      else
        msg="both error, differently: ref='$(printf '%s' "$rlines" | tr '\n' '|' | head -c 200)' rs='$(printf '%s' "$slines" | tr '\n' '|' | head -c 200)'"
      fi
    fi
    # ref_scan.R's NOTE: scanFasta() itself disagrees with the raw summary file
    if grep -q "NOTE" "$out/$tag.ref.log" 2>/dev/null; then ok=0; msg="$msg; $(grep -h -m1 NOTE "$out/$tag.ref.log")"; fi
    if [ $ok = 1 ]; then echo "PASS  $tag  ($msg)"; pass=$((pass+1)); else echo "FAIL  $tag  ($msg)"; fail=$((fail+1)); fi
  done
done
echo "scan: $pass passed, $fail failed"
[ $fail -eq 0 ]
