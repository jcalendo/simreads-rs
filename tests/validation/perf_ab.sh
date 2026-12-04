#!/usr/bin/env bash
# A/B timing of two simreads binaries on the perf.sh cases, runs interleaved (A B A B ...)
# so that thermal or background drift affects both alike. No R needed.
# Usage: perf_ab.sh OUTDIR N BINARY_A BINARY_B [CASE...]
# CASE is one of yeast_1M_pe gencode_10M_pe gencode_10M_nc gencode_1M_nc gencode_1M_t1l1 scan_gencode
# (default: all). Prints per case: median wall seconds of A and B, B/A, and all runs.
# Needs bench-data/ (GENCODE v50, yeast R64-1-1) and GNU time (gtime on macOS).
set -u
here="$(cd "$(dirname "$0")" && pwd)"; root="$(cd "$here/../.." && pwd)"
O="$1"; N="$2"; A="$3"; B="$4"; shift 4
cases=("$@"); [ ${#cases[@]} -gt 0 ] || cases=(yeast_1M_pe gencode_10M_pe gencode_10M_nc gencode_1M_t1l1 scan_gencode)
mkdir -p "$O"; O="$(cd "$O" && pwd)"
G="$root/bench-data/gencode.v50.transcripts.fa.gz"; Y="$root/bench-data/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz"
tm=$(command -v gtime || echo /usr/bin/time)
mkexpr() { "$A" scan --quiet --simplify-transcript-names "$1" | awk -F'\t' -v s="$2" 'NR>1{srand(s+NR); v=(NR%3==0)?0:exp(4*rand()-2); printf "%s\t%.17g\n",$1,v}'; }
[ -f "$O/g.tsv" ] || mkexpr "$G" 3 > "$O/g.tsv"
[ -f "$O/y.tsv" ] || mkexpr "$Y" 2 > "$O/y.tsv"
args() { # CASE -> the arguments after the binary
  local S=(sim --simplify-transcript-names --output-prefix "$O/p" --seed 1 --paired-end)
  case $1 in
    yeast_1M_pe) echo "${S[*]} --transcript-file $Y --expression-levels $O/y.tsv --library-size 1e6" ;;
    gencode_10M_pe) echo "${S[*]} --transcript-file $G --expression-levels $O/g.tsv --library-size 1e7" ;;
    gencode_10M_nc) echo "${S[*]} --transcript-file $G --expression-levels $O/g.tsv --library-size 1e7 --no-compress" ;;
    gencode_1M_nc) echo "${S[*]} --transcript-file $G --expression-levels $O/g.tsv --library-size 1e6 --no-compress" ;;
    gencode_1M_t1l1) echo "${S[*]} --transcript-file $G --expression-levels $O/g.tsv --library-size 1e6 --threads 1 --compression-level 1" ;;
    scan_gencode) echo "scan --quiet -o $O/scan.tsv $G" ;;
    *) echo "unknown case $1" >&2; exit 2 ;;
  esac
}
one() { rm -f "$O"/p_R?.fastq*; "$tm" -f "%e" "$@" 2>&1 >/dev/null | tail -1; }
med() { printf '%s\n' "$@" | sort -n | sed -n "$(( ($# + 1) / 2 ))p"; }
for c in "${cases[@]}"; do
  a=(); b=()
  read -r -a cmd <<< "$(args "$c")"
  for i in $(seq "$N"); do
    a+=("$(one "$A" "${cmd[@]}")")
    b+=("$(one "$B" "${cmd[@]}")")
  done
  ma=$(med "${a[@]}"); mb=$(med "${b[@]}")
  printf '%-18s A %6.2f s  B %6.2f s  B/A %5.3f   (A: %s| B: %s)\n' "$c" "$ma" "$mb" "$(echo "$mb / $ma" | bc -l)" "${a[*]} " "${b[*]} "
done
rm -f "$O"/p_R?.fastq*
