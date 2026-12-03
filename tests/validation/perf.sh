#!/usr/bin/env bash
# Timing set for performance work (no R needed). Median of N runs per case, wall seconds and peak RSS.
# Usage: perf.sh OUTDIR [N=3] [BINARY=target/release/simreads]
# Needs bench-data/ (GENCODE v50, yeast R64-1-1) and GNU time (gtime on macOS).
set -u
here="$(cd "$(dirname "$0")" && pwd)"; root="$(cd "$here/../.." && pwd)"
O="$1"; N="${2:-3}"; bin="${3:-$root/target/release/simreads}"
mkdir -p "$O"; O="$(cd "$O" && pwd)"
G="$root/bench-data/gencode.v50.transcripts.fa.gz"; Y="$root/bench-data/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz"
tm=$(command -v gtime || echo /usr/bin/time)
mkexpr() { "$bin" scan --quiet --simplify-transcript-names "$1" | awk -F'\t' -v s="$2" 'NR>1{srand(s+NR); v=(NR%3==0)?0:exp(4*rand()-2); printf "%s\t%.17g\n",$1,v}'; }
[ -f "$O/g.tsv" ] || mkexpr "$G" 3 > "$O/g.tsv"
[ -f "$O/y.tsv" ] || mkexpr "$Y" 2 > "$O/y.tsv"
case_() {
  local tag=$1; shift; local ts=()
  for i in $(seq "$N"); do
    rm -f "$O"/p_R?.fastq*
    ts+=("$("$tm" -f "%e %M" "$@" 2>&1 >/dev/null | tail -1)")
  done
  local med; med=$(printf '%s\n' "${ts[@]}" | sort -n | sed -n "$(( (N+1)/2 ))p")
  printf '%-22s %7.2f s  %6d MB   (runs: %s)\n' "$tag" "${med% *}" $(( ${med#* } / 1024 )) "$(printf '%s ' "${ts[@]%% *}")"
}
S=(sim --simplify-transcript-names --output-prefix "$O/p")
case_ yeast_1M_pe      "$bin" "${S[@]}" --transcript-file "$Y" --expression-levels "$O/y.tsv" --seed 1 --library-size 1e6 --paired-end
case_ gencode_10M_pe   "$bin" "${S[@]}" --transcript-file "$G" --expression-levels "$O/g.tsv" --seed 1 --library-size 1e7 --paired-end
case_ gencode_10M_nc   "$bin" "${S[@]}" --transcript-file "$G" --expression-levels "$O/g.tsv" --seed 1 --library-size 1e7 --paired-end --no-compress
case_ gencode_1M_t1l1  "$bin" "${S[@]}" --transcript-file "$G" --expression-levels "$O/g.tsv" --seed 1 --library-size 1e6 --paired-end --threads 1 --compression-level 1
case_ scan_gencode     "$bin" scan --quiet -o "$O/scan.tsv" "$G"
rm -f "$O"/p_R?.fastq*
