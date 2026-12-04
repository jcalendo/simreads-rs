# Sourced by the differential scripts. Refuses to run (exit 2) unless both sides can run:
# otherwise every "both error" case would pass vacuously.
# The R check runs once per runner script: the runner exports SIMREADS_PREFLIGHT_TOKEN=<its PID>,
# and a child script skips the check only if that token equals its parent's PID. An inherited or
# hand-set variable therefore never disables the check.
bin="${SIMREADS:-$here/../../target/release/simreads}"
if [ ! -x "$bin" ]; then
  echo "preflight: simreads binary not found or not executable: $bin (run cargo build --release)" >&2; exit 2
fi
for t in gzip cmp Rscript bc; do
  command -v "$t" >/dev/null 2>&1 || { echo "preflight: required tool not found: $t" >&2; exit 2; }
done
command -v md5sum >/dev/null 2>&1 || command -v md5 >/dev/null 2>&1 || { echo "preflight: need md5sum or md5" >&2; exit 2; }
# R's read.delim / type.convert treat white space per locale; the reference runs use UTF-8.
if [ -z "${LC_ALL:-}" ]; then
  if locale -a 2>/dev/null | grep -qix 'C.UTF-8\|C.utf8'; then export LC_ALL=C.UTF-8; else export LC_ALL=en_US.UTF-8; fi
fi
if [ "${SIMREADS_PREFLIGHT_TOKEN:-}" != "$PPID" ]; then
  want="${RSUBREAD_VERSION:-2.28.0}"
  pf_err="${TMPDIR:-/tmp}/simreads-preflight.$$"
  if ! Rscript -e "suppressPackageStartupMessages(library(Rsubread))
    v <- as.character(packageVersion('Rsubread'))
    if (v != '$want') stop('Rsubread ', v, ' installed; pinned version is $want')
    if (!identical(RNGkind()[1:3], c('Mersenne-Twister', 'Inversion', 'Rejection'))) stop('non-default RNGkind')
    if (!l10n_info()[['UTF-8']]) stop('R is not running in a UTF-8 locale')
    cat(R.version.string, R.version[['platform']], paste('Rsubread', v), Sys.getlocale('LC_CTYPE'), sep = ', ')" \
      >"$pf_err.out" 2>"$pf_err"; then
    echo "preflight: R/Rsubread check failed: $(cat "$pf_err")" >&2
    rm -f "$pf_err" "$pf_err.out"; exit 2
  fi
  # the reference build, once per run, for the log
  pf_rev="$(git -C "$here" describe --always --dirty 2>/dev/null)"
  echo "preflight: $(cat "$pf_err.out"); $("$bin" --version 2>/dev/null)${pf_rev:+ (git $pf_rev)}"
  rm -f "$pf_err" "$pf_err.out"
fi
export SIMREADS_PREFLIGHT_TOKEN=$$
# gzip -dc decompresses a path on every platform; Apple's zcat does not (it looks for FILE.gz.Z).
gunz() { gzip -dc -- "$1"; }
