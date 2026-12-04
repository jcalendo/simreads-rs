# Changelog

All notable changes are recorded here. Versions follow
[Semantic Versioning](https://semver.org/). Any change to the reads produced for
a given input and seed is a breaking change, unless it fixes a difference from
the pinned Rsubread version.

## [Unreleased]

### Changed

- The default `--compression-level` is now 5 (was 6). libdeflate level 5 gives files
  about the size of Rsubread's zlib level 6 output, with about 30% less compression
  CPU time; GENCODE 10M pairs with default settings went from 18.5 s to 14.1 s on an
  i5-9600K. The decompressed reads are unchanged; only the `.gz` bytes differ.
  Use `--compression-level 6` for the previous files.

### Added

- Test harness: a case where R and `simreads` both fail now passes only if it names
  the expected error on each side (`rerr=`/`serr=` in `diff_sim.sh`); before, any
  shared failure passed. The simulation grid grows from 72 to 120 cases: the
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
