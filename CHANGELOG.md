# Changelog

All notable changes are recorded here. Versions follow
[Semantic Versioning](https://semver.org/). Any change to the reads produced for
a given input and seed is a breaking change, unless it fixes a difference from
the pinned Rsubread version.

## [Unreleased]

### Fixed (R compatibility)

Inputs that R handles in a well-defined way are now emulated instead of refused, and
where R stops with an error, `simreads` stops with R's message, in R's order. Each was
reproduced in R 4.6.2 / Rsubread 2.28.0 first (docs/FIDELITY.md §3, §5a, §7):

- A transcript named `NA` is accepted (R passes it to C as the string `"NA"`).
- Transcript names that are not UTF-8 are accepted where R never decodes them, and
  refused with R's `invalid multibyte string at '<e9>tx'` where `type.convert()` does
  (a port of `isBlankString()` with glibc's UTF-8 `mbrtowc()` and `iswspace()`,
  `src/rmath/mbcs.rs`). Unicode spaces such as U+3000 now count as blank, as in R,
  both in names and after numbers in the expression table.
- Sequence bytes >= 0x80 are accepted for single-end reads with `strandSpecific = 1`,
  which Rsubread never reverse-complements.
- A transcript name containing a line break (a header `>` alone followed by another
  header) is refused with a clear message (Rsubread crashes); before, the run failed
  later with a misleading "not in the FASTA file".
- `fragment.length.sd` of 0, ±Inf or NaN, an infinite mean or an infinite expression
  level: R's "NA in probability vector", reached by the same arithmetic (they were
  refused up front with another message). A negative sd works as |sd|, as in R.
- `fragment.length.min`/`max` that are NA after `as.integer()`: R's
  `'from'`/`'to' must be a finite number`.
- NA fragment lengths from `.simFragments()`'s short-transcript loop: R's
  `NAs in foreign function call (arg 6)`.
- Numeric arguments are parsed with R's `R_strtod` (as `as.numeric()` or an R literal
  would read them), not Rust's correctly rounded parser, which gives a different double
  for about 1 in 8,000 long decimals (e.g. `--fragment-length-mean 589.62660889`).
- Trailing Unicode white space after a numeric argument (U+3000, U+2003) is accepted,
  as `as.numeric()` does; `--library-size` and `--read-length` accept negative values
  (R's own range errors follow).
- NA after `as.integer(x + 0.5)` for `library.size`/`read.length`, and a NaN
  `fragment.length.min`/`max`/`mean`, give R's "missing value where TRUE/FALSE needed",
  each at the check where R stops (a `min` below `read.length` before a NaN `max`).
- Paths follow `.check_and_NormPath()`: a `transcript.file` or `quality.reference`
  that does not resolve gives `normalizePath()`'s `path[1]="...": No such file or
  directory` (or `Not a directory`, ...) where R stops; tabs, `\026`/`\027` and paths of
  990+ characters are refused with Rsubread's messages; the quality-file message shows
  the normalized path, as the C code gets it; `~` is expanded.
- The expression table is always read first, as the harness's `read.delim()` does: a
  missing table, a directory, or negative/all-zero levels in a FIFO are no longer
  reported after argument or FASTA errors.
- A UTF-8 byte-order mark at the start of the first transcript name (which
  `read.delim()` strips in `scanFasta()`, after which Rsubread crashes) is refused.
- `path.expand()` as in R (an empty or unset HOME, `~user`), the expanded path in
  messages and for an output prefix, R's `nchar()` error for a path that is not UTF-8,
  empty paths passed on, file names in messages byte for byte.
- `--seed` is read with `as.integer()` semantics (`1.9`, `1e3`, `0x10`), and NA gives
  `set.seed()`'s "supplied seed is not a valid integer".
- `as.integer()` NA at -2^31 (R's NA_integer_) for `library.size`/`read.length`.
- A directory as the FASTA reads as empty, as with `fopen()`.
- After the line-width error, Rsubread's second error ("a transcript has no
  sequence") or duplicate warning is printed; a gzip data error in the first
  300,000 bytes gives Rsubread's `ERR  INFLATINHG` lines and "cannot open the fasta
  file as input".
- Output: R2 is created even when R1 cannot be, with Rsubread's "Error: cannot create
  the output file."; a write error is reported as "cannot write the output file".
- Transcript names in Rsubread's FASTA messages are printed byte for byte; path
  validity follows glibc's UTF-8 decoder, and `nchar()`'s error comes before the
  tab/splitor checks for an invalid path.
- A working directory that is not writable stops `sim` and `scan` with Rsubread's
  "cannot open the putput file", as `scanFasta()`'s summary file does in R.
- gzip members with a trailer or header cut short are read as Rsubread reads them
  (missing bytes are -1; CRC32/ISIZE unchecked); only the cases where Rsubread hangs
  or reads garbage are refused. The working-directory check creates the summary file
  as `fopen()` does (a deleted directory fails too).
- Transcript names that `type.convert()` makes numeric or logical are refused only
  where R reaches `.C()`; R's earlier errors come first, and `.C()`'s "NAs in foreign
  function call (arg 4)" / "NA/NaN/Inf ..." / "complex NA/NaN/Inf ..." are emulated,
  and finite numeric names get R's later "(arg 6)" error where R gives it. Bytes after a
  gzip member that inflate to nothing are read as Rsubread does, including an empty
  deflate stream that Rsubread treats as a member (a member after it is read too; linear
  in the input, like Rsubread); a
  hanging gzip header in the preloaded part is refused at the open.
- The quality reference is read after the fragments are simulated, as Rsubread's C code
  does, so a bad quality file is reported only when R would get that far; a quality
  string without `\n` is refused only after the whole file loads (R reports a later
  wrong-length chunk first, e.g. 249-byte lines at read length 249).

### Performance

Simulated output is unchanged: `golden.sh` against `76e2cfb` gives identical output
on all 29 simulation cases, and every R suite passes (docs/VALIDATION.md §7).
Measured on Linux with an i7-1360P (docs/BENCHMARKS.md), branch head `d38dfd8`
against `76e2cfb`; yeast 1M pairs with defaults is unchanged (1.11 s):

- `scan` computes MD5s on worker threads and writes its table without `format!`:
  GENCODE 3.59 s → 1.35 s.
- Transcripts are hashed for the replicate warning in the background from load on;
  FASTA lines are parsed without copies, with one name index; an exact fast path for
  the long-double division; large buffers are left to the OS at exit. GENCODE 1M
  pairs with 1 thread and level 1: 4.68 s → 2.62 s; GENCODE 10M pairs with defaults:
  13.28 s → 12.94 s.

### Changed

- The default `--compression-level` is now 5 (was 6). libdeflate level 5 gives files
  about the size of Rsubread's zlib level 6 output, with about 30% less compression
  CPU time; GENCODE 10M pairs with default settings went from 18.5 s to 14.1 s on an
  i5-9600K. The decompressed reads are unchanged; only the `.gz` bytes differ.
  Use `--compression-level 6` for the previous files.

### Added

- `tests/validation/run_compat.sh`: 249 differential cases (the script's count) at the edges of
  `simReads()`: CRLF FASTA, 27 transcript-name sets, a fragment-length sweep, short
  transcripts, quality-file quirks, argument boundaries and R's argument errors, paths,
  gzip containers and the empty-line merge corpus in simulations. 17 more edge FASTA
  files (44 in all) for messages after the line-width error, raw name bytes and gzip
  headers, trailers and data after a member.
- Fuzzers: `ref_frag_fuzz.R` (1,500 seeded `.simFragments()` cases, checked by
  `cargo test`) and `fuzz_sim.py` (end-to-end random FASTA, levels, quality files and
  arguments through `diff_sim.sh`; 500 cases per run).
- `rmultinom` reference vectors on which a double-precision division instead of R's
  long double picks the other `rbinom` algorithm; the known mutation gap is closed.
- `ref_rmath.R`: `type.convert()` and numeric-field corpora with invalid UTF-8 and
  Unicode white space (20,000 name sets, 4,966 fields).
- Harness: `diff_scan.sh` requires R's error line in a both-error case and fails on
  `ref_scan.R`'s NOTE; `diff_sim.sh` compares the replicate-sequence warning; each
  run logs the R build and the `simreads` revision.
- `tests/validation/profile_report.py` (per-function CPU from a samply profile) and
  `perf_ab.sh` (interleaved A/B timing of two binaries).

- Test harness: a case where R and `simreads` both fail now passes only if it names
  the expected error on each side (`rerr=`/`serr=` in `diff_sim.sh`); before, any
  shared failure passed. The simulation grid grows from 72 to 121 cases: the
  `stirlerr()` branches reached by fragment mean/sd ratios 2.5–2.9, extreme and
  malformed expression values, every argument check in `simReads()`, malformed FASTA
  files in a simulation, quality files ignored without sequencing errors, and
  synthetic inputs from `make_sim_datasets.py` (IUPAC codes, N runs, lowercase, U,
  short transcripts, skewed and sparse expression, binned, low, Phred+64, CRLF and
  mixed-length quality references). `run_datasets.sh` runs the same kinds of input
  at yeast scale and a sparse GENCODE profile. The `dgamma` reference grid grows
  from 90 to 270 parameter pairs.
- `tests/validation/run_qualf.sh`: differential regression cases using real 50, 125 and
  150 bp quality references (downloaded and checksum-pinned, not stored in the repo).
- `simreads sim`: byte-exact reimplementation of `Rsubread::simReads()`
  (Rsubread 2.28.0, R 4.6.2). Supports single- and paired-end reads, all
  three `strandSpecific` settings, truth in read names, the embedded 75 and
  100 bp quality references and custom ones, and all fragment-length
  parameters. Expression levels come from a TSV matched by transcript ID.
- `simreads scan`: byte-exact reimplementation of `Rsubread::scanFasta()`.
- `simreads cite`: prints the Rsubread and R citations.
- Parallel gzip output (`--threads`, default 6), `--compression-level`,
  `--no-compress`.
- Differential test suite against R and Rsubread (`tests/`,
  `tests/validation/`).

### Validation notes

- An independent review of the port against the Rsubread and R sources found
  seven divergences. Each was reproduced in R and then fixed:
  - Gzipped FASTA files with empty lines are now read as Rsubread reads them,
    including its line-merge bug (docs/FIDELITY.md §3.1).
  - Transcript names are checked with a literal port of `type.convert()`.
    Name sets like `{TRUE, 1}` were refused although R keeps them as text, and
    `{0x1p3, 1}` was accepted although R converts it.
  - Expression fields are parsed as `scan()` parses them: spaces are dropped,
    a blank field is NA, and `NAN` is NaN.
  - Fractional `--fragment-length-min/max` and `--strand-specific 1.0` are
    accepted, as R accepts them.

### Fixed

- `--seed -2147483648` is refused. It is R's integer `NA`, and `set.seed()`
  refuses it; `simreads` used to accept it.

### Validation notes (2026-12-04)

- Re-validated on Linux x86_64 (glibc 2.39) at `c25d969`, covering the performance
  work and the expanded suites, which had been checked against R only on macOS. All
  suites pass (docs/VALIDATION.md §6). Linux and macOS produce byte-identical reads
  for all 82 simulations both ran; the golden manifest is
  `tests/validation/golden/linux-x86_64-2026-12-04.tsv`.
- Rsubread writes **no** FASTQ files (not empty ones) for a gzipped or wrong-length
  quality reference, on Linux as on macOS. docs/FIDELITY.md §4 is corrected.

### Validation notes (2026-12-03)

- Validated on macOS 15 x86_64 against R 4.6.2 and Rsubread 2.28.0 on the
  same machine. All suites pass (docs/VALIDATION.md §5).
- The differential scripts could report a pass without comparing anything on
  macOS (Apple `zcat`) or when Rsubread or the binary was missing. Fixed, with
  a preflight check.
- Added `golden.sh` (old-vs-new build equivalence), `run_extras.sh`,
  `manifest.py`, a committed golden manifest, `.gitattributes`, and
  `SHA256SUMS` for the fixtures and embedded quality references.

### Not supported

- `legacy = TRUE` (an explicit error).
- Inputs for which Rsubread's behaviour is undefined (see
  [docs/FIDELITY.md](docs/FIDELITY.md) §7): an explicit error.
