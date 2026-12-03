#!/usr/bin/env bash
# Wall-clock benchmark: Rsubread::simReads vs simreads on the same inputs.
# Usage: bench.sh OUTDIR FASTA EXPR_TSV LIBSIZE [extra simreads flags, e.g. --paired-end --simplify-transcript-names]
# R is run once (it is slow); simreads three times per setting (median reported).
# Every simreads output is checked against R's before its time is reported.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
. "$here/preflight.sh"
O="$1"; fa="$2"; ex="$3"; lib="$4"; shift 4
extra=("$@")
mkdir -p "$O"
pe=0; simp=0
for f in "${extra[@]}"; do
  [ "$f" = --paired-end ] && pe=1
  [ "$f" = --simplify-transcript-names ] && simp=1
done
# GNU time (gtime on macOS via `brew install gnu-time`): "%e %M" = seconds, peak RSS in KB.
gtime_bin=$(command -v gtime || { /usr/bin/time -f %e true >/dev/null 2>&1 && echo /usr/bin/time; }) \
  || { echo "bench.sh needs GNU time (gtime)" >&2; exit 2; }
t() { "$gtime_bin" -f "%e %M" "$@" 2>&1 >/dev/null | tail -1; }
bytes() { local n=0 f; for f in "$@"; do n=$((n + $(wc -c < "$f"))); done; echo $n; }
rt=$(t Rscript "$here/ref_sim.R" fasta="$fa" expr="$ex" prefix="$O/ref" seed=1 lib="$lib" rl=75 truth=0 err=1 qref= \
     pe=$pe min=75 max=500 mean=180 sd=40 simplify=$simp ss=0)
ref_md5=$(cat "$O"/ref_R?.fastq.gz | gzip -dc | md5sum)
echo "R simReads: ${rt% *} s, peak RSS $(( ${rt#* } / 1024 )) MB"
for cfg in "6 5" "6 6" "1 6" "16 6" "6 1" "16 1" "6 nc"; do
  set -- $cfg; th=$1; lv=$2
  opt=(--threads "$th"); [ "$lv" = nc ] && opt+=(--no-compress) || opt+=(--compression-level "$lv")
  ts=()
  for i in 1 2 3; do
    rm -f "$O"/rs_R?.fastq*
    r=$(t "$bin" sim --transcript-file "$fa" --expression-levels "$ex" --output-prefix "$O/rs" --seed 1 \
        --library-size "$lib" "${extra[@]}" "${opt[@]}")
    ts+=("$r")
  done
  if [ "$lv" = nc ]; then md5=$(cat "$O"/rs_R?.fastq | md5sum); else md5=$(cat "$O"/rs_R?.fastq.gz | gzip -dc | md5sum); fi
  [ "$md5" = "$ref_md5" ] || { echo "OUTPUT DIFFERS from R (threads=$th level=$lv)"; exit 1; }
  med=$(printf '%s\n' "${ts[@]}" | sort -n | sed -n 2p)
  echo "simreads threads=$th level=$lv: ${med% *} s, peak RSS $(( ${med#* } / 1024 )) MB, size $(bytes "$O"/rs_R?.fastq*) B"
done
