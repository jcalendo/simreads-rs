# Validation

This page records how `simreads` was checked against Rsubread: what was
compared, on which data, with which versions, and where checking is thin.
The behaviour being checked is specified in [FIDELITY.md](FIDELITY.md).

**Criterion.** For every case, the decompressed FASTQ files (R1 and R2) and
the per-transcript table must be byte-identical to R's. If R stops with an
error or crashes, `simreads` must also exit with an error. A case passes only
under these conditions.

## Reference versions (pinned)

| Component | Version |
|---|---|
| Rsubread | 2.28.0 (Bioconductor 3.24, git `ee4f9a7`) |
| R | 4.6.2 (Ubuntu package `r-base 4.6.2-2.2404.0`), default RNG kinds |
| OS / libc | Pop!_OS 24.04 LTS, glibc 2.39, x86_64, kernel 7.2.15 |
| Rust | rustc 1.100.1. Crates: see `Cargo.lock` (zlib-rs 0.6.9, rustc_apfloat 0.2.3, md-5 0.11.0; output compression later moved from zlib-rs to libdeflate 1.26, which changes only the gzip bytes) |

Rsubread 2.29.0 (git `73e65a8`) is also covered: `git diff ee4f9a7 73e65a8`
changes only the version in `DESCRIPTION`, so every source file used here is
identical to 2.28.0. The validation was not re-run against a 2.29.0 build.

Validation was last run in full on 2026-12-04, on the Linux platform above,
at commit `c25d969` (see "Linux x86_64 re-run" below). The first full run
was on 2026-12-02.

A second, independent platform was validated on 2026-12-03 (see
"macOS x86_64 run" below):

| Component | Version |
|---|---|
| Rsubread | 2.28.0 (Bioconductor 3.24), built from source with Homebrew LLVM clang, `-O3 -mtune=native` |
| R | 4.6.2 CRAN build `x86_64-apple-darwin20`, default RNG kinds, `sizeof(long double)` 16 (x87) |
| OS / libc | macOS 15.8.3 (Intel Core i5-9600K), Apple libm (libSystem) |
| Rust | rustc 1.100.1, same `Cargo.lock` |

## Layers of testing

### 1. Ported R routines, bit for bit (`cargo test`)

`tests/validation/ref_rmath.R` and `ref_frag.R` write reference values from R
itself. The Rust tests compare against them exactly: equal bit patterns for
doubles, equal integers, and equal RNG stream position after each call.

| Test | What it covers |
|---|---|
| `set_seed_and_runif` | `set.seed` scrambling for 8 seeds, including negative, 0 and ±2³¹−1, plus 24,000 `runif` draws |
| `rbinom_matches` | 156 (n, p) cases × 400 draws, both rbinom algorithms (inversion and BTPE) |
| `rmultinom_matches` | 35 cases, K up to 250,000 categories, sizes up to 10⁷, zero probabilities |
| `sample_int_matches` | 54 cases, Walker alias and inversion, around the `nc > 200` threshold |
| `dgamma_log_matches` | 270 shape/scale pairs × 2,004 x values (541,080 values), including mean/sd ratios 2.5–2.9, which reach three branches of `stirlerr()` the other pairs miss |
| `long_double_reductions_match` | `sum`, `mean`, `cumsum` in x87 long double, 40 vectors, including overflow paths |
| `r_strtod_matches_read_delim` | 280,023 number strings read by `read.delim` |
| `numeric_field_matches_read_delim` | 30,015 awkward expression fields (spaces, NA forms, hex, signs) |
| `type_convert_matches_r` | 20,000 transcript-name sets typed by `type.convert` |
| `fragments_vs_r` | `Rsubread:::.simFragments()` output, read positions and lengths |
| x87 cross-check (unit test) | the `long double` emulation against the real x87 FPU, 1.6 million operations |

### 2. End-to-end differential tests against Rsubread

The scripts in `tests/validation/` run R and `simreads` on the same inputs and
compare the outputs:
* `diff_scan.sh` compares `scan` with Rsubread's own `.faSummary` output;
* `diff_sim.sh` compares `sim` with `set.seed(S); simReads(...)`.

A case where both sides fail passes only if it names the expected failure:
`rerr=REGEX` must match R's log and `serr=REGEX` the `simreads` error. A
both-error case without them fails, and so does a case with them where
either side succeeds. Before this rule, any shared failure (a typo in a
generated table, a missing file) passed silently.

| Suite | Cases | Result |
|---|---|---|
| Edge-case FASTA files (`make_edge_fastas.py`): line limits, CRLF, empty transcripts, duplicate names, gzip/bgzip/multi-member, odd names. Each file with and without `simplify` | 54 | 54 pass |
| Gzipped FASTA with empty lines (`make_gz_blank_fastas.py`): 120 files covering gzip -1/-6/-9, pigz, bgzip, `Z_FULL_FLUSH` and multi-member, each file with and without `simplify` | 240 | 240 pass |
| Simulation grid (`run_sim_grid.sh`, details below) | 120 | 120 pass |
| Real transcriptomes (`run_real.sh`, below) | 4 scan + 10 sim | 14 pass |
| Yeast-scale datasets (`run_datasets.sh`): the yeast cDNA with IUPAC codes, N runs, lowercase and U injected, at 2×10⁵–10⁶ reads; skewed and sparse expression; the derived quality references; a sparse GENCODE profile (20 of 670,670 transcripts expressed) | 11 | 11 pass |

The simulation grid covers:
* seeds 1, 42 and −7;
* single- and paired-end reads, `strandSpecific` 0/1/2, with and without truth in names;
* no sequencing errors, read lengths 10–100, and a custom 50 bp quality reference;
* a gzipped quality file, wrong-length and empty quality files;
* `simplify`, NA expression values, library sizes 1, 999.5 and 200,000;
* wide, narrow, degenerate and shape < 1 fragment distributions, and a negative sd;
* gzip and bgzip input, and the argument errors;
* the cases from the review below;
* fragment mean/sd ratios 2.60, 2.70 and 2.86, the `stirlerr()` branches above;
* expression values: subnormal, a 10¹² to 10⁻¹² dynamic range, hex, signs, `.5`, `5.`, CRLF and a
  byte-order mark; negative, `Inf`, overflowing, all-NA and non-numeric values (errors);
* every check in `simReads()` and `.simFragments()`: library size 0, 2³¹, >10⁸ and NaN, read length
  0 and 0.4, max < min, mean < 1, NaN mean or min, infinite max, sd 0 and `Inf`;
* a quality file (gzipped, wrong length or missing) together with `simulate.sequencing.error = FALSE`,
  which `simReads()` ignores;
* malformed FASTA files in a simulation: empty, duplicate names, header only, empty name, sequence
  before the first header;
* synthetic inputs from `make_sim_datasets.py` (fixed seed, nothing committed): 1,500 transcripts with
  IUPAC codes, N runs, lowercase, U and all-N transcripts, under log-normal, power-law and sparse
  expression; 1,206 transcripts of 1–700 bp, so that most fragments go through `.simFragments()`'s
  redraw and the shortest get none; quality references binned NovaSeq-style, half Phred 0–10, all
  Phred 0, Phred+64, and CRLF or mixed-length (errors).

In the gzip corpus, Rsubread's empty-line merge (FIDELITY.md §3.1) changes the
result in 30 of the 38 files that it accepts without `simplify`. In 164 of the
240 cases, both R and `simreads` stop with the line-width error.

### 3. Real data

| Dataset | Source | File SHA-256 |
|---|---|---|
| Human GENCODE v50 transcripts (670,670 transcripts, 1.58 GB uncompressed) | `ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.transcripts.fa.gz`. Its MD5 (`4d5bd41b247480e12c0b370490f52ddd`) matched the release's `MD5SUMS` | `5a320f524d73b5793518eb19b118829033713443d0f42af20a67bb31cc06cf56` |
| *S. cerevisiae* R64-1-1 cDNA (6,612 transcripts), Ensembl | `ftp.ensembl.org/pub/current_fasta/saccharomyces_cerevisiae/cdna/`, downloaded 2026-12-02 and again 2026-12-03 (identical). Its checksum matched `CHECKSUMS` | `3cc5b6bb7ff166cffac5c45317dad7052d06431f43f709ed14b33779702dc6a4` |

The expression levels were drawn in R: log-normal, a third set to zero and 50
set to NA. They were written with 15 or 17 significant digits, so the parsed
values depend on R's own number parser.

| Case | Reads | Result | R | simreads |
|---|---|---|---|---|
| `scan` yeast, with and without simplify | – | identical | | |
| `scan` GENCODE, with and without simplify | – | identical | | |
| yeast SE, ss=0 | 1M | identical | 11.7 s | 1.2 s |
| yeast PE, ss=1, truth names | 1M | identical | 22.9 s | 2.2 s |
| yeast PE, ss=2, 100 bp | 1M | identical | 28.3 s | 2.6 s |
| yeast SE, no errors, truth names | 0.5M | identical | 4.3 s | 0.4 s |
| yeast PE, 50 bp, fragments 50–800 (mean 250, sd 80) | 0.5M | identical | 5.3 s | 0.5 s |
| yeast, full (unsimplified) names | – | both error: one header contains `"`; R crashes, simreads refuses | | |
| GENCODE PE, ss=0, truth names | 1M | identical | 50.8 s | 5.7 s |
| GENCODE SE, ss=2 | 1M | identical | 39.3 s | 4.6 s |
| GENCODE full names, PE, ss=1, 100 bp, seed −3 | 1M | identical | 63.8 s | 6.6 s |
| GENCODE PE | 10M | identical | 251.4 s | 23.6 s |

Times are wall clock from the validation run, including R's start-up. For
controlled timings see [BENCHMARKS.md](BENCHMARKS.md).

### 4. Independent adversarial review

Five independent reviewers each compared one part of the port line by line
with the R and Rsubread sources: the RNG and distributions; the math, number
parsing and long double; the fragment model and arguments; read generation
and output; and FASTA and gzip input. Each was told to report only
divergences it could reproduce by running both programs. They reported seven,
all reproduced in R and all fixed. Each fix has a regression test in the grid
or the unit tests:

1. Gzipped FASTA with empty lines: the upstream line-merge bug was not
   emulated. Now emulated (FIDELITY.md §3.1).
2. Transcript-name sets such as `{TRUE, 1}` and `{true, false}` were refused,
   but R keeps them as text.
3. Name sets such as `{0x1p3, 1}` and `{" ", 1}` were accepted, but R
   converts them to numbers and then crashes. (2 and 3 were fixed by a literal
   port of `type.convert`.)
4. An expression field of only spaces was refused; R reads it as NA (0).
5. An expression value `NAN` was refused; R reads it as NaN (0).
6. Fractional fragment min/max values were refused; R truncates them.
7. A NUL byte in the quality reference is refused even in one contrived case
   where Rsubread's behaviour is defined. Kept as a refusal and documented
   (FIDELITY.md §7).

The RNG and distribution reviewer found nothing. The math reviewer additionally
ran 560,000 random `dgamma` cases and 3,000 long-double reductions against R
with no difference.

### 5. macOS x86_64 run (2026-12-03)

Everything above was repeated on macOS with the versions in the second table
under "Reference versions". Both R and `simreads` use Apple's libm, so this
compares R and `simreads` on the same platform. On its own it does not show
that macOS output equals Linux output; §6 compares the two. The decompressed-output MD5s of every case are
committed in `tests/validation/golden/macos-x86_64-2026-12-03.tsv` (written by
`tests/validation/manifest.py`) so that a Linux run can be diffed against
them.

| Suite | Result |
|---|---|
| `cargo test --release` (R references generated on the Mac; includes the x87 hardware cross-check) | 18/18 pass |
| Edge-case FASTA scans | 54/54 pass |
| Gzip corpus with empty lines (GNU gzip 1.15, pigz, bgzip) | 240/240 pass; both error in 164, the same count as on Linux |
| Simulation grid | 72/72 pass |
| Real data: 4 scans and 10 sims, including GENCODE 10M pairs (R 469.6 s, `simreads` 26.7 s) | 14/14 pass |
| Extra checks (`run_extras.sh`): thread counts 1–64 and levels 1/6/9/uncompressed against R; read lengths 101, 150, 248 and 249/250 with custom quality references and 250 without errors; seeds 0, ±(2³¹−1), −2³¹ and 2³¹; a 0x80–0xFF quality reference; an all-zero expression table; `scan` to stdout; a 12 MB uncompressed FASTA | 26/26 pass |
| Real quality references (`run_qualf.sh`): ENCODE-derived 20k-string files at 50, 125 and 150 bp (downloaded, pinned by SHA-256), single- and paired-end, 200k reads each, yeast | 6/6 pass |
| `bench.sh`, yeast 1M pairs, six thread/level settings | all identical to R |

**Re-run after the performance work (commit `d085b30`).** The suites above
(edge scans, gzip corpus, grid, real data including GENCODE 10M pairs, extras,
real quality references, `bench.sh`) were all repeated against R on the same
machine. Every case passed, and the decompressed-output MD5s of the real-data
cases are unchanged. Each performance commit was also checked with
`tests/validation/golden.sh`, which runs the old and new binaries on 86 cases
and requires byte-identical stdout, stderr, exit status and decompressed
FASTQ. Every few commits, part of the R suite was re-run as well.

Found and fixed during this run:
* **Seed −2147483648.** This is R's integer `NA`, and `set.seed()` refuses it.
  `simreads` accepted it and produced reads. It is now refused.
* **The harness could pass without comparing.**
  * Apple's `zcat FILE.gz` fails, so `cmp <(zcat a) <(zcat b)` compared two
    empty streams and passed even for different files. The scripts now use
    `gzip -dc` and check that decompression succeeded.
  * A missing `simreads` binary or a missing or wrong Rsubread made every
    "both error" case pass. `preflight.sh` now stops the run (exit 2)
    instead.
  * The scripts needed bash ≥ 4 and GNU `time`/`du`. They now run with
    macOS's bash 3.2 and BSD tools.
* **CI.** `bgzip` was used before the `tabix` package that provides it was
  installed.

Observed here: for a gzipped or wrong-length quality reference, Rsubread
on macOS writes **no** FASTQ files, while FIDELITY.md §4 said that empty
FASTQ files are created. Rechecked on Linux in §6: Linux behaves the same as
macOS, and FIDELITY.md is corrected.

The longest quality reference Rsubread can read is 248 bp: `fgets(buf, 250)`
returns at most 249 bytes, including the newline. Read lengths 249 and 250
therefore work only with `--no-sequencing-error`. `simreads` behaves the same.

### 6. Linux x86_64 re-run (2026-12-04)

Everything changed after the first Linux run (commit `d589f22`) had been
checked against R only on macOS: the performance commits, the change of
default compression level to 5, and the test expansion in `c25d969`
(named-error rule, grid 72 → 120, 180 more `dgamma` pairs, `run_datasets.sh`).
All suites were repeated on the Linux platform in the first table under
"Reference versions" (Intel Core i7-1360P, 16 threads), at commit `c25d969`.
The decompressed-output MD5s are in
`tests/validation/golden/linux-x86_64-2026-12-04.tsv`.

| Suite | Result |
|---|---|
| `cargo test --release` (R references regenerated on this machine; includes the x87 hardware cross-check) | 21/21 pass (18 on macOS; the performance commits added 3 unit tests) |
| Edge-case FASTA scans | 54/54 pass |
| Gzip corpus with empty lines | 240/240 pass; both error in 164, as on 2026-12-02 and on macOS |
| Simulation grid | 120/120 pass, 33 of them named both-error cases |
| Real data: 4 scans and 10 sims | 14/14 pass |
| Yeast-scale datasets (`run_datasets.sh`) | 11/11 pass |
| Extra checks (`run_extras.sh`), including thread counts 1–64 and levels 1/5/6/9/uncompressed against R | 35/35 pass (the log has a 36th PASS line: the R reference run for the thread/level checks, which the script does not count) |
| Real quality references (`run_qualf.sh`) | 6/6 pass |
| `golden.sh` against `d589f22` (no R): 86 cases, decompressed R1/R2, stdout, stderr, exit status | 86/86 identical |

Real-data times (wall clock, including R's start-up; the machine was otherwise
idle):

| Case | Reads | R | simreads |
|---|---|---|---|
| yeast SE, ss=0 | 1M | 11.6 s | 0.5 s |
| yeast PE, ss=1, truth names | 1M | 23.4 s | 1.1 s |
| yeast PE, ss=2, 100 bp | 1M | 28.3 s | 1.3 s |
| yeast SE, no errors, truth names | 0.5M | 4.3 s | 0.2 s |
| yeast PE, 50 bp, fragments 50–800 | 0.5M | 5.2 s | 0.2 s |
| GENCODE PE, ss=0, truth names | 1M | 52.2 s | 2.8 s |
| GENCODE SE, ss=2 | 1M | 40.3 s | 2.2 s |
| GENCODE full names, PE, ss=1, 100 bp, seed −3 | 1M | 64.7 s | 3.7 s |
| GENCODE PE | 10M | 253.4 s | 10.8 s |

As on 2026-12-02, R crashes (segmentation fault after an assertion in
`RsimReads.c`) on the yeast file with full names, and `simreads` refuses it.

**Linux output equals macOS output.** Every output row of the macOS manifest
is also in the Linux manifest, unchanged: 82 simulations (including GENCODE
10M pairs, and the R-compared reference run that each thread/level check must
match on its own platform; those checks are not manifest rows), 199 cases where
both fail, 115 scans, 39 scan tables and the two input FASTA hashes. So on
x86_64, glibc 2.39 and Apple's libm give byte-identical reads for every case
both platforms ran. The Linux manifest has 65 more rows (the 48 grid cases,
11 datasets and 6 quality-reference cases added after the macOS manifest was
written). To repeat the comparison:
`diff <(grep -v '^#' tests/validation/golden/macos-x86_64-2026-12-03.tsv) <(grep -v '^#' tests/validation/golden/linux-x86_64-2026-12-04.tsv)`,
which shows only those additions and the R reference rows below.

**R's reference files differ between the platforms.** Five of the eleven
files written by `ref_rmath.R` have different hashes on Linux and macOS:
`dgamma.txt`, `sample.txt`, `strtod_in.txt`, `strtod_out.txt` and `vec.txt`.
This is not the 180 new `dgamma` pairs: the `d589f22` version of the script,
run on Linux, gives the same five differences. `strtod_out.txt` holds R's
parse of `strtod_in.txt`, so it differs because its input differs. The likely
cause is the platform's libm and C library (`exp`, `10^x`, `dgamma`,
`sprintf("%e")`, `format()` in those sections), but this is not confirmed:
`rbinom.txt` and `rmultinom.txt` also go through libm and are identical, and
the compiler (clang on macOS, GCC on Linux) may matter too. The macOS files
were not kept, so the differing values were not located one by one. The other
six files (`unif`, `rbinom`, `rmultinom`, `typecvt`, `numfield`, `frag`) are
identical. `cargo test` passes against each platform's own files, so
`simreads` matches R on both. Whatever the cause, it did not reach any
simulated read in this run.

**Gzipped or wrong-length quality reference (the open item from §5).**
Checked by hand on Linux with `basic.fa`, 500 pairs, 50 bp: for `q50.txt.gz`
and for 49-byte strings, `simReads()` prints the C message, raises no R
error, returns the 12-row table and creates **no** FASTQ files. A valid
50-byte file in the same session writes 2 × 1,000 reads, identical to
`simreads`. So Linux behaves as macOS, and FIDELITY.md §4 was wrong to say
that empty files are created; it is corrected. `simreads` exits with status
1 and also creates no files.

### 7. Compatibility hardening and fuzzing (Linux, 2026-12-04, branch `perf-and-compat`)

After the performance work on this branch, new tests looked for inputs where
`simreads` and R disagree. Where R behaves in a well-defined way, `simreads`
now emulates it, including R's error messages and the order in which R stops
(CHANGELOG.md, FIDELITY.md §3, §5a, §7). Where R crashes, hangs or reads
freed memory, `simreads` still refuses.

**New suites and fuzzers.**

| Suite | What it covers | Size |
|---|---|---|
| `run_compat.sh` (inputs from `make_compat_inputs.py`) | CRLF FASTA; 27 transcript-name sets (NA, Latin-1, UTF-8, U+00A0/U+3000, 996 bytes, byte-order mark, names that `type.convert()` makes numeric); fragment-length sweep (sd 1–8 by 0.25, extreme means, min = max, max far above the longest transcript, sd 0/Inf/NaN/negative); short transcripts; the quality-file sniff quirk; argument boundaries and R's argument errors; paths (`~`, missing, directories, tabs, 990+ characters, invalid UTF-8, read-only working directory); unusual gzip containers; the empty-line gzip corpus inside a simulation | 249 cases |
| `fuzz_sim.py` | random FASTA (line widths 1–997, IUPAC, lowercase, odd bytes, blank lines, CRLF, gzip, duplicates, odd names), expression tables, quality files and arguments, each through `diff_sim.sh`; a case where both fail must match a named pair of errors | 500 cases per seed |
| `ref_frag_fuzz.R` + `tests/fragments_vs_r.rs` | `.simFragments()`: 1–100,000 transcripts, lengths 1–10,000, log-normal, sparse, tied, subnormal and huge levels, wide parameters; the table, the RNG position afterwards, or R's error message | 1,500 cases |
| `ref_rmath.R` section 11 + `literal_matches_as_numeric` | R's `as.numeric()` on decimal strings, against the `R_strtod` port | 130,020 values |
| Edge FASTA files (`make_edge_fastas.py`) | 16 files added: messages after the line-width error, raw name bytes, gzip headers and trailers cut short, data after a member | 43 files, 86 cases (a 44th, `gz_after_stream_end_many.fa.gz`, was added after the final run and passes 2/2 against R) |

**Review rounds.** Nine rounds of independent review were run, each with
adversarial verification: every claimed difference had to be reproduced in R
by a second agent. Rounds 7–9 also ran fresh fuzzers against R:
- 1,200 simulation cases on new seeds;
- about 250 transcript-name sets;
- about 500 gzip files with data after a member, including data across the
  1 MiB input-buffer refill and the 300,000-byte preload, and a 4 GiB file.

| Round | Confirmed differences | Fixed in |
|---|---|---|
| 1 (whole branch) | R's error order, replicate warning, multibyte message; then R's number parser for arguments | `e77b107`, `158c76f` |
| 2 | 9 | `f27c52a` |
| 3 | about 12 (some documented instead) | `d7e9a2d` |
| 4 | 4 | `6287e9a` |
| 5 | 3 | `2c019b8` |
| 6 | 3 | `ccaa363` |
| 7 | 3 | `4ce4047` |
| 8 | 2 (a 4 GiB length wrap from round 6's gzip fix `ccaa363`, quadratic re-buffering from round 7's `4ce4047`) | `d38dfd8` |
| 9 | 0 | |

The counts per round come from the review notes of this work, which are not
in the repository. The round 7–9 fuzzers were run from scratch directories and
are not committed. Each fix has a regression case in `run_compat.sh`, the edge
corpus or the unit tests. The exception is the round-8 fix: the edge file
`gz_after_stream_end_many.fa.gz` (5,000 garbage streams) checks its result, but
the 4 GiB wrap and the quadratic time were checked once by hand (a 4 GiB file
against R, and 200,000 streams in 0.04 s instead of 35.8 s). The one other
commit, `e7fb4cd`, updated a test expectation in `run_extras.sh`: since `d7e9a2d`,
`simreads` gives R's own seed message.

**Final run.** All suites were run against R 4.6.2 / Rsubread 2.28.0 on the
Linux machine of §6, at commit `d38dfd8`.

| Suite | Result |
|---|---|
| `cargo test --release` | 30/30 pass |
| Edge-case FASTA scans | 86/86 pass |
| Gzip corpus with empty lines | 240/240 pass |
| Simulation grid | 121/121 pass |
| Extra checks (`run_extras.sh`) | 35/35 pass (the log has a 36th PASS line, the R reference run) |
| Real quality references | 6/6 pass |
| Yeast-scale datasets | 11/11 pass |
| `run_compat.sh` | 249/249 pass (the log has a 250th PASS line, the `defaults` reference run that `defaults_minimal` uses) |
| `fuzz_sim.py`, seed 20261204 | 500/500 pass (96 where both fail with the same named error) |
| Real data: 4 scans and 10 sims, including GENCODE 10M pairs | 14/14 pass |

The manifest is `tests/validation/golden/linux-x86_64-2026-12-04-d38dfd8.tsv`,
with 1,315 rows. It has every row of `linux-x86_64-2026-12-04.tsv` (commit
`c25d969`). All 123 shared simulations and all shared scan and error rows are
unchanged. The one row that differs is R's own `rmultinom.txt` reference file,
which gained the 12 division vectors described below. The 802 new rows come
from:
- `fuzz_sim.py` (500);
- `run_compat.sh` (244);
- the 16 new edge FASTA files (52);
- 5 new R reference files;
- 1 new grid case (`minmax_3e9`).

## Where validation is thin (known gaps)

* **Platform.** Tested on x86_64 Linux with glibc 2.39 and on x86_64 macOS 15
  with Apple libm, each against R on the same machine. The two platforms
  gave byte-identical reads for all 82 simulations they share (§6). Not tested: arm64,
  Windows, other glibc versions and musl. `simreads` calls the system's
  `exp`, `log`, `pow`, `lgamma` etc. as R does, so another libm, `long double`
  format or compiler could change results. See "Cross-platform gaps" below.
* **Test sensitivity.** A deliberate change to one long-double division in
  `rmultinom` was once *not* caught by `rmultinom_matches`. Closed in §7:
  `ref_rmath.R` now has 12 vectors where `size * pp` lands on 30, where
  `rbinom` switches between inversion and BTPE. Doing the division in double
  then picks the other algorithm, and the mutated build fails on all 12.
* **Parameter ranges.** Library sizes were tested up to 10⁷ (Rsubread allows
  10⁸). Read lengths 10–250 and quality references of 50, 75, 100, 101, 125,
  150 and 248–250 bp were tested. Fragment-length shapes are covered by the
  `dgamma` grid. Parameter regions where R would call `lgammafn` with
  arguments not ported here fail loudly instead.
* **Code coverage.** With `cargo llvm-cov`, `cargo test` and the R suites
  above except the GENCODE real-data cases reach 92% of lines (2,880 of
  3,132) at commit `64c8cf3`, before the grid additions. The remaining lines
  are mostly error exits for inputs Rsubread cannot handle (FIDELITY.md §7),
  corrupt gzip input, I/O failures, and R's handling of an overflowing sum in
  `mean()`, which log densities cannot reach. To measure:
  `eval "$(cargo llvm-cov show-env --sh)"; cargo llvm-cov clean --workspace`,
  then `cargo test --release`, `cargo build --release` and the suites with
  `SIMREADS=target/release/simreads`, then `cargo llvm-cov report --release`.
* **Names.** Unicode white space (U+00A0, U+3000), Latin-1 and other
  non-UTF-8 bytes, a byte-order mark, and numeric, logical and complex name
  sets are now tested against R (§7), in the C.UTF-8 locale only (as every
  Linux suite runs). Other locales were not tested for these cases.
* **Gzip.** Rsubread's reader was emulated from its source. It was checked on:
  - the 120-file empty-line corpus and two real files;
  - stored, sync-flushed and full-flushed streams, empty members, and
    FNAME/FCOMMENT/FHCRC/FEXTRA headers (§7);
  - headers and trailers cut short, and about 500 fuzzed files with data after
    a member.

  Not tested: streams from compressors other than gzip, pigz, bgzip and zlib,
  and files over 4 GiB except one hand-made case.
* **Undefined behaviour.** Inputs where Rsubread's behaviour is undefined are
  refused (FIDELITY.md §7). They are not, and cannot be, compared.

## Cross-platform gaps

Found on 2026-12-03 by five independent reviewers, one per area, with three
reviewers then trying to refute each finding. Of 52 candidates, 31 distinct
gaps survived. None can be closed on one machine: each needs the differential
suite run on the platform named. "Reference" means R and Rsubread on that same
platform. A divergence there is still a bug in `simreads`.

**High: output is expected to differ until handled.**

| Gap | Platforms | Why |
|---|---|---|
| FMA contraction | Linux aarch64, macOS arm64, Windows arm64, x86-64-v3 builds of R | GCC (`-ffp-contract=fast`) and clang (`on`) fuse `a*b+c` in R's nmath and in Rsubread. Rust never fuses. Affected: `ebd0` (`dgamma.rs:356`), the `ADD1` macro, `rbinom` setup (`dist.rs:91-114`) and `logcf`. |
| `long double` format | macOS and Windows arm64 (64-bit), Linux aarch64 (128-bit) | `ld.rs` always emulates x87 80-bit. Affected: `sum`, `mean`, `cumsum`, `rmultinom` and `R_strtod`. |
| `RAND_MAX` | Windows | Hardcoded to 2³¹−1 (`reads.rs:15`). mingw-w64 defines 0x7fff, which changes every `myrand` draw. |
| `long` width | Windows (LLP64) | The `myrand` state, `read_pick_i` and `long_random_val` are 64-bit in the port. Check the Rsubread sources for plain `long`. |
| libm | Windows | Rtools-built R and the Rust binary may resolve `exp`, `log`, `pow` and `lgamma` from different libraries (UCRT or mingw-w64). |

**Medium.**
* `char` signedness. On Linux aarch64, plain `char` is unsigned. A custom
  quality reference with bytes ≥ 0x80 would then go through a different
  error model (`reads.rs:161`).
* `pow(10, x)` → `__exp10`. LLVM makes this rewrite on Darwin, both in
  `simreads` and in clang-built Rsubread (see `libm.rs`). A GCC-built
  Rsubread on macOS is untested.
* `lgamma` in `stirlerr`, which runs when the fragment shape is in [2, 6.25].
  It is not correctly rounded in any libm.
* A static or musl build would use its own libm, not R's.
* glibc version and ifunc variant. These are never compared across machines.
* Rosetta. Mixing x86_64 R with an arm64 `simreads`, or the reverse.
* Windows: text-mode `fopen` in Rsubread (CR stripping, 0x1A). Not
  converting line endings matters here, and is now enforced by
  `.gitattributes` and `SHA256SUMS`.
* `toupper` depends on the locale in Rsubread but is ASCII-only in the port.
  R's `iswspace` differs between C libraries.
* The gzip line-merge emulation was checked only against GNU gzip, pigz,
  bgzip and Linux zlib output.
* Thread count, compression level, read lengths 101–250, library sizes
  above 10⁷ and real data are not in CI.
* The R build used in CI is not the one documented above, and nothing
  records which R build ran.

**Low.**
* Subnormal `exp` results.
* R built with `--disable-long-double`.
* 32-bit x87 builds of R.
* The x87 cross-check skips multiply, conversions and comparisons, and is
  compiled out off x86_64.
* Windows CRLF in R's `write.table` output.
* UTF-8 byte-order mark and console encoding on Windows.
* `simReads` expands `~` in paths; `simreads` does not.

**Proposed CI matrix.** Run the R differential (`run_sim_grid.sh`, the edge and
gzip-corpus scans, and `cargo test` with references generated on the runner) on:
* ubuntu-24.04 (x86_64)
* ubuntu-24.04-arm
* macos-13 (x86_64)
* macos-14 (arm64)
* windows-2022

Each job also diffs its decompressed-output MD5s against the committed
manifest in `tests/validation/golden/`. Until a platform passes, `simreads`
should warn when run there.

## Upstream issues found

These were found while porting and reproduced in R 4.6.2 with Rsubread 2.28.0.
`simreads` reproduces each of them, or fails loudly where the behaviour is
undefined. None has been reported yet. Reports are to be made by hand to the
Rsubread maintainers.

1. `seekgz_gets` (src/seek-zlib.c:446-466): when the binary search hits an
   empty line exactly, it sets `idx = high_idx` instead of `mid_idx`. Several
   lines of a gzipped FASTA then merge into one.
2. A gzipped quality reference is never read: `autozip_open` returns 1 for
   gzip input, and `load_rand_quality_strings` treats that as failure.
   `simReads()` then returns its table without an R error, and no FASTQ
   files are written.
3. Quality strings of the wrong length have the same effect: no R error and
   no FASTQ files.

## How to reproduce

```sh
cargo build --release
mkdir -p out
Rscript tests/validation/ref_rmath.R tests/data/rmath
Rscript tests/validation/ref_frag.R tests/data/rmath
Rscript tests/validation/ref_frag_fuzz.R tests/data/rmath
cargo test --release
python3 tests/validation/make_edge_fastas.py tests/data/edge
tests/validation/diff_scan.sh out/scan tests/data/edge/*.fa* > out/scan-edge.log
python3 tests/validation/make_gz_blank_fastas.py out/gzblank
tests/validation/diff_scan.sh out/gzb out/gzblank/*.fa.gz > out/gzblank.log
tests/validation/run_sim_grid.sh out/grid > out/grid.log
tests/validation/run_real.sh out/real bench-data/gencode.v50.transcripts.fa.gz bench-data/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz > out/real.log
tests/validation/run_extras.sh out/extras bench-data/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz > out/extras.log
tests/validation/run_qualf.sh out/qualf bench-data/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz > out/qualf.log
tests/validation/run_datasets.sh out/datasets bench-data/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz bench-data/gencode.v50.transcripts.fa.gz > out/datasets.log
tests/validation/run_compat.sh out/compat bench-data/gencode.v50.transcripts.fa.gz > out/compat.log
python3 -I tests/validation/fuzz_sim.py out/fuzz 500 20261204 8 > out/fuzz.log
python3 -I tests/validation/manifest.py out > golden-manifest.tsv
```

`manifest.py` reads the `*.log` files and the scan tables in `out/scan` and
`out/*/scan`, and hashes the input FASTAs in `bench-data/`; the log names
above are the suite names used in the committed manifests, so a new manifest
can be diffed against them directly.

On macOS, put GNU gzip first in `PATH` (`brew install gzip pigz gnu-time`)
and run with a UTF-8 locale. All scripts first check, through
`tests/validation/preflight.sh`, that the binary and the pinned Rsubread are
present.

For performance work, `tests/validation/golden.sh OUTDIR BASE_REV` compares
the current build with a baseline revision on a fixed case matrix: decompressed
R1/R2, stdout, stderr and exit status. It needs no R.

## Upgrade policy

The pinned versions change only on purpose. To move to a new Rsubread or R:
1. Diff the upstream sources used here (R/simReads.R, src/RsimReads.c,
   src/gen_rand_reads.c, src/core.c, src/hashtable.c, src/seek-zlib.c; R's
   RNG.c, random.c, nmath, util.c, scan.c, utils/src/io.c) against the pinned
   versions.
2. Port every change.
3. Re-run all of the above.
4. Update the versions here, in README.md, CREDITS.md and the CI workflow.

A release states the Rsubread and R versions it reproduces.
