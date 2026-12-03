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
| Rust | rustc 1.100.1. Crates: see `Cargo.lock` (zlib-rs 0.6.9, rustc_apfloat 0.2.3, md-5 0.11.0) |

Validation was last run in full on 2026-12-02.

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
| `dgamma_log_matches` | 90 shape/scale pairs × 2,004 x values (180,360 values) |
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

| Suite | Cases | Result |
|---|---|---|
| Edge-case FASTA files (`make_edge_fastas.py`): line limits, CRLF, empty transcripts, duplicate names, gzip/bgzip/multi-member, odd names. Each file with and without `simplify` | 54 | 54 pass |
| Gzipped FASTA with empty lines (`make_gz_blank_fastas.py`): 120 files covering gzip -1/-6/-9, pigz, bgzip, `Z_FULL_FLUSH` and multi-member, each file with and without `simplify` | 240 | 240 pass |
| Simulation grid (`run_sim_grid.sh`, details below) | 72 | 72 pass |
| Real transcriptomes (`run_real.sh`, below) | 4 scan + 10 sim | 14 pass |

The simulation grid covers:
* seeds 1, 42 and −7;
* single- and paired-end reads, `strandSpecific` 0/1/2, with and without truth in names;
* no sequencing errors, read lengths 10–100, and a custom 50 bp quality reference;
* a gzipped quality file, wrong-length and empty quality files;
* `simplify`, NA expression values, library sizes 1, 999.5 and 200,000;
* wide, narrow, degenerate and shape < 1 fragment distributions, and a negative sd;
* gzip and bgzip input, and the argument errors;
* the cases from the review below.

In the gzip corpus, Rsubread's empty-line merge (FIDELITY.md §3.1) changes the
result in 30 of the 38 files that it accepts without `simplify`. In 164 of the
240 cases, both R and `simreads` stop with the line-width error.

### 3. Real data

| Dataset | Source | File SHA-256 |
|---|---|---|
| Human GENCODE v50 transcripts (670,670 transcripts, 1.58 GB uncompressed) | `ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/gencode.v50.transcripts.fa.gz`. Its MD5 matched the release's `MD5SUMS` | `5a320f52…cf56` |
| *S. cerevisiae* R64-1-1 cDNA (6,612 transcripts), Ensembl | `ftp.ensembl.org/pub/current_fasta/saccharomyces_cerevisiae/cdna/`, downloaded 2026-12-02. Its checksum matched `CHECKSUMS` | `3cc5b6bb…a4` |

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

## Where validation is thin (known gaps)

* **Platform.** Only x86_64 Linux with glibc 2.39 was tested. `simreads`
  calls glibc's `exp`, `log`, `pow`, `lgamma` etc. as R does, so another libm
  could change results.
* **Test sensitivity.** In a mutation check, a deliberate change to one
  long-double division in `rmultinom` was *not* caught by `rmultinom_matches`.
  That operation rarely changes the rounded result, so it is protected only by
  being a literal port. Other mutations tried (for example in `cumsum`) were
  caught.
* **Parameter ranges.** Library sizes were tested up to 10⁷ (Rsubread allows
  10⁸) and read lengths up to 100 bp (Rsubread allows 250). Custom quality
  references were tested only at 50 bp. Fragment-length shapes are covered by
  the `dgamma` grid. Parameter regions where R would call `lgammafn` with
  arguments not ported here fail loudly instead.
* **Names.** The `type.convert` port handles ASCII white space. R's UTF-8
  locale also treats Unicode white space as blank. Names made only of
  non-ASCII white space were not tested.
* **Gzip.** Rsubread's reader was emulated from its source and checked on 120
  generated files and two real ones. Gzip streams from other compressors (for
  example ones with stored or empty blocks in unusual places) were not
  tested.
* **Undefined behaviour.** Inputs where Rsubread's behaviour is undefined are
  refused (FIDELITY.md §7). They are not, and cannot be, compared.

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
   `simReads()` then writes empty FASTQ files without an R error.
3. Quality strings of the wrong length also give empty FASTQ files without an
   R error.

## How to reproduce

```sh
cargo build --release
Rscript tests/validation/ref_rmath.R tests/data/rmath
Rscript tests/validation/ref_frag.R tests/data/rmath
cargo test --release
python3 tests/validation/make_edge_fastas.py tests/data/edge
tests/validation/diff_scan.sh out/scan tests/data/edge/*.fa*
python3 tests/validation/make_gz_blank_fastas.py out/gzblank
tests/validation/diff_scan.sh out/gzb out/gzblank/*.fa.gz
tests/validation/run_sim_grid.sh out/grid
tests/validation/run_real.sh out/real gencode.v50.transcripts.fa.gz Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz
```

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
