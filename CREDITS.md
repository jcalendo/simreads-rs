# Credits

`simreads` is a reimplementation in Rust of the `simReads()` and `scanFasta()`
functions of the Bioconductor package **Rsubread**. Every algorithm, default,
file format and behaviour in this tool comes from Rsubread. This project only
re-expresses that work in another language. It could not have been written, or
validated, without the original.

**If you use `simreads` in published work, please cite Rsubread:**

> Liao Y, Smyth GK and Shi W (2019). The R package Rsubread is easier, faster,
> cheaper and better for alignment and quantification of RNA sequencing reads.
> *Nucleic Acids Research* 47(8), e47. doi:[10.1093/nar/gkz114](https://doi.org/10.1093/nar/gkz114)

## Original work

| Component | Authors | Version reproduced | Licence |
|---|---|---|---|
| Rsubread `simReads()`, `scanFasta()` (R/simReads.R, src/RsimReads.c, src/gen_rand_reads.c, src/core.c, src/hashtable.c, src/input-files.c, src/seek-zlib.c) | Wei Shi, Yang Liao, Gordon K. Smyth (with contributions from Jenny Dai) | Rsubread 2.28.0 (Bioconductor 3.24, git `ee4f9a7`) | GPL (>= 3) |
| Fragment simulation (`.simFragments`) | Gordon K. Smyth | as above | GPL (>= 3) |
| Reference quality strings (`assets/qualf/*.txt`), copied verbatim from Rsubread `inst/qualf` | Rsubread authors (derived from SRA runs SRR3649332 and SRR3045231) | as above | GPL (>= 3) |
| R random-number generation and distribution code ported here: Mersenne-Twister seeding (`RNG.c`), `rbinom.c`, `rmultinom.c`, `sample()` (`random.c`), `revsort` (`sort.c`), `dgamma`/`dpois_raw`/`stirlerr`/`ebd0`/`log1pmx`/`gammafn` (nmath), `R_strtod5` (`util.c`), numeric field reading (`scan.c`), `type.convert()` (`utils/src/io.c`), long-double `sum`/`mean`/`cumsum` (`summary.c`, `cum.c`) | The R Core Team and the R Foundation; nmath authors incl. Catherine Loader (`bd0`), Morten Welinder (`ebd0`), Martin Maechler; Mersenne-Twister by Makoto Matsumoto and Takuji Nishimura | R 4.6.2 | GPL (>= 2) |

The embedded quality files are unmodified (MD5
`5f3496a46fe7f4f91682b1ad80506948` for the 75 bp file and
`a17fa93fa3e77af18deaab47f4211f29` for the 100 bp file).

To reproduce Rsubread's output byte-for-byte, `simreads` has to replay R's
random-number stream exactly. That is why parts of R itself are ported. Please
also cite R when you use this tool:

> R Core Team (2026). *R: A Language and Environment for Statistical Computing.*
> R Foundation for Statistical Computing, Vienna, Austria. <https://www.R-project.org/>

## Rust libraries

`clap`, `anyhow`, `libdeflater` (Rust bindings to Eric Biggers' libdeflate, MIT
licence, used to compress the FASTQ output), `libz-rs-sys` (zlib's API on
zlib-rs, used to reproduce Rsubread's block-wise gzip reader), `memchr`, `md-5` (RustCrypto),
and `rustc_apfloat` (the Rust port of LLVM's APFloat, used to emulate x87
80-bit `long double` arithmetic). See `Cargo.toml` and `Cargo.lock` for the
exact versions.
