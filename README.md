# simreads

[![rewrites.bio - Follows best practice principles for rewriting bioinformatics tools with AI](https://rewrites.bio/badges/rewrites-bio.svg)](https://rewrites.bio)

`simreads` is a command-line reimplementation, in Rust, of `simReads()` and
`scanFasta()` from the Bioconductor package
[Rsubread](https://bioconductor.org/packages/Rsubread/) by **Wei Shi, Yang Liao
and Gordon K. Smyth**. It simulates RNA-seq reads from a transcript FASTA and a
table of expression levels.

Its one goal is to give **the same reads as Rsubread, faster**. For the same
inputs and seed, the decompressed FASTQ files from

```sh
simreads sim --seed 1 --transcript-file tx.fa.gz --expression-levels expr.tsv --output-prefix sim
```

are byte-identical to those from

```r
set.seed(1)
Rsubread::simReads("tx.fa.gz", expr, "sim")
```

All of the science here (the fragment model, the error model, the quality
references, the defaults) is Rsubread's. If you use `simreads`, **please cite
Rsubread**:

> Liao Y, Smyth GK and Shi W (2019). The R package Rsubread is easier, faster,
> cheaper and better for alignment and quantification of RNA sequencing reads.
> *Nucleic Acids Research* 47(8), e47. doi:[10.1093/nar/gkz114](https://doi.org/10.1093/nar/gkz114)

`simreads cite` prints this citation. See [CREDITS.md](CREDITS.md) for
everything this project builds on, including the parts of R it ports.

## Status

Pre-release. Validated against **Rsubread 2.28.0** (Bioconductor 3.24) and
**R 4.6.2** on x86_64 Linux and x86_64 macOS (each against R on the same
machine). See [docs/VALIDATION.md](docs/VALIDATION.md) for
what was tested and where testing is thin.
Rsubread 2.29.0 is also covered: its `simReads()` and `scanFasta()` sources
are identical to 2.28.0's (only the version number changed).

## Install

```sh
cargo install --path .
```

This needs Rust 1.88 or later. Floating-point fidelity relies on the system's
libm, so only the validated platforms are covered: x86_64 Linux with glibc 2.39
and x86_64 macOS 15, which give identical reads (docs/VALIDATION.md §6).

## Usage

### Simulate reads

```sh
simreads sim \
  --transcript-file gencode.v50.transcripts.fa.gz \
  --expression-levels expr.tsv \
  --output-prefix sim \
  --seed 20261202 \
  --library-size 1e6 \
  --paired-end
```

Arguments match `simReads()` one for one (`--library-size` is
`library.size`, and so on; `simreads sim --help` lists them). The defaults are
Rsubread's. The differences:

| Rsubread | simreads |
|---|---|
| `set.seed(S)` before the call | `--seed S` (required) |
| `expression.levels`: a numeric vector, in FASTA order | `--expression-levels`: a TSV of `TranscriptID<TAB>level`, matched by ID; `NA` or empty means 0 |
| the per-transcript table returned as a data frame | written to standard output as TSV (`TranscriptID`, `Length`, `NReads`) |
| `legacy = TRUE` | not supported (error) |
| always gzip, zlib level 6 | gzip by default (libdeflate level 5, about the size of zlib level 6); `--compression-level 1..9`, `--no-compress`, `--threads` (default 6) |

The transcript IDs in the TSV are the FASTA names after
`--simplify-transcript-names`, if you use that flag. To make the TSV in R from a
vector `expr` that is in FASTA order:

```r
fa <- Rsubread::scanFasta("tx.fa.gz")
write.table(data.frame(fa$TranscriptID, expr), "expr.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
```

Values are parsed exactly as `read.delim()` parses them (see
[docs/FIDELITY.md](docs/FIDELITY.md) §5). Write them with enough digits
(`format(expr, digits = 17)`) if they must equal a vector you already have in R.

### Summarise a FASTA

```sh
simreads scan gencode.v50.transcripts.fa.gz -o summary.tsv
```

This prints the same table as `Rsubread::scanFasta()`.

## How exact is exact?

[docs/FIDELITY.md](docs/FIDELITY.md) is the full contract. In short:

* `simreads` replays R's random-number stream: Mersenne-Twister seeding,
  `rmultinom`, `sample.int` (Walker alias and inversion), `runif`, and R's
  `long double` sums. It then runs Rsubread's own C generator (`myrand`).
* It reproduces Rsubread's quirks, such as half-weight end positions, the
  1,000-byte FASTA line limit and `simplify` cutting at `|` or space.
* Where Rsubread's behaviour is undefined (for example transcript names that
  `read.delim` would mangle), `simreads` stops with an error rather than guess.
* Only the decompressed FASTQ is compared. The gzip bytes differ, because the
  compressor is different and output is written as several gzip members.

## Performance

Reads are generated in one thread, because Rsubread's generator is sequential
and has no jump-ahead. Compression runs in parallel. See
[docs/BENCHMARKS.md](docs/BENCHMARKS.md) for timings against Rsubread on
GENCODE and yeast, with the hardware and commands used. Summary: about 10× faster than Rsubread (GENCODE, 10M read pairs: 252 s in R, 24 s with simreads).

## AI disclosure

This port was written by **Claude Code** (Anthropic's Claude Opus 5.5 model),
directed and reviewed by a human maintainer, following the
[rewrites.bio](https://rewrites.bio) principles.

How it was checked:

* Every ported R routine is compared, bit for bit, against values R itself
  produces (`tests/rmath_vs_r.rs`, `tests/fragments_vs_r.rs`). The x87
  `long double` emulation is cross-checked against the real FPU.
* End-to-end, the FASTQ output is compared with Rsubread's on synthetic edge
  cases, on the human GENCODE and yeast transcriptomes, across seeds, single-
  and paired-end, strandedness settings, read lengths and quality references.
  Any byte difference fails the test.
* Independent AI reviewers, each prompted to find divergences, compared the
  port line by line with the R and Rsubread sources and had to reproduce
  every claim by running both programs. All seven divergences they found
  were confirmed in R and fixed.

Where checking is thin, and what was not tested, is listed in
[docs/VALIDATION.md](docs/VALIDATION.md). Please report any difference from
Rsubread as a bug in `simreads`.

## Licence

GPL-3.0-or-later, the same as Rsubread. See [LICENSE](LICENSE).
