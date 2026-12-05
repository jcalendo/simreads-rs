# Fidelity specification

This document is the behavioural contract `simreads` implements. It was
derived by reading the reference sources: Rsubread 2.28.0 (`ee4f9a7`) and
R 4.6.2. Every item gives the source location it comes from. Each item is
covered by a differential test against the reference (see
[VALIDATION.md](VALIDATION.md)).

**Equivalence target:** for the same inputs and the same seed `S`, the
**decompressed** FASTQ files written by `simreads sim --seed S ...` are
byte-identical to those written by `set.seed(S); Rsubread::simReads(...)` in
R 4.6.2 on x86_64 Linux, using the default RNG kinds (`Mersenne-Twister`,
`Inversion`, `Rejection`). The gzip container bytes are not compared, because
they depend on the compressor (libdeflate) and the compression level.

## 1. The random-number stream

Rsubread's output is a deterministic function of R's RNG state. The draws are
consumed in this order:

| # | Consumer | Draws | Source |
|---|---|---|---|
| 1 | `scanFasta()` inside `simReads()` calls `gen_rnaseq_reads_main`, which calls `myrand_srand(0)` | 4 × `unif_rand()` (the result is discarded) | src/gen_rand_reads.c:972-980, src/core.c:837-863 |
| 2 | `rmultinom(1, library.size, prob)` | `rbinom` (BTPE / inversion) per transcript, in order, stopping when no fragments are left | R nmath/rmultinom.c, nmath/rbinom.c |
| 3 | `sample.int(frag.len.n, library.size, TRUE, prob)` | Walker alias (`nc > 200`) using `R_unif_index` (rejection sampling on `rbits`) + `unif_rand`, else inversion on the reverse-sorted probabilities | R main/random.c:312-400, 462-500 |
| 4 | Short-transcript redraws: for `j` in `1:WhichFragMax` with `n > 0` matching transcripts, `sample.int(j, n, TRUE, frag.len.p[1:j])` | as in #3 | R/simReads.R:114-125 |
| 5 | `runif(library.size)` | `unif_rand()` each (rejecting values outside (0,1), which cannot happen with Mersenne-Twister) | R nmath/runif.c |
| 6 | `simRead_at_main` calls `myrand_srand(0)` | 4 × `unif_rand()` → 64-bit seed; then 9 discarded `myrand_rand()` | src/RsimReads.c:320, src/core.c |
| 7 | Read-order start index | 4 × `myrand_rand() & 0xffff` | src/RsimReads.c:321-324 |
| 8 | Per read: strand (if `strandSpecific == 0`), then R1, then R2 if paired | `myrand_rand() % 2`; per mate: `long_random_val()` (8 calls) to pick a quality string, then one call per non-`N` base plus one more when a substitution happens | src/RsimReads.c:331-347, 50-108; src/hashtable.c:26-37,117 |

## 2. Floating-point details that must be reproduced

* R accumulates in `long double` (x87 80-bit, 64-bit mantissa on x86_64) in
  `sum()`, `mean()` (two-pass), `cumsum()` and inside `rmultinom()`
  (`p_tot`, `prob[k] / p_tot` rounded to double, `p_tot -= prob[k]`).
  `simreads` emulates this exactly with `rustc_apfloat::ieee::X87DoubleExtended`.
* `FixupProb` (both `sample` and `rmultinom`) sums the positive entries in
  `double`, then divides.
* `dgamma(log = TRUE)` follows R 4.6.2: `dpois_raw` uses `ebd0` (with the
  `bd0_scale` table), `stirlerr` and `log1pmx`. `exp`, `log`, `log1p`, `pow`,
  `lgamma`, `log2` and `sqrt` all come from the same glibc libm that R uses.
* `(mean / sd)^2` is computed as `x * x` (`R_POW` special case).
* `R_pow_di` (repeated squaring) is used for `q^n` in `rbinom`.
* Start position: `1L + as.integer(runif * (TraLen - FragLen) + 0.5)`. This
  rounding gives the two extreme positions half weight. It is reproduced as is.
* Sequencing error: `float randv = r * 1. / RAND_MAX;`,
  `float errorp = pow(10, 3.3 - q * .1);`, substitute when
  `randv < errorp * 1.3333333333` (a double comparison). `N` bases are skipped.
  The new base is `"ACGT"[myrand_rand() % 4]`. The quality byte is read as a
  signed `char`.

## 3. Input parsing (FASTA, both `scanFasta` and the simulator)

* Plain or gzip input is detected from the first two bytes (`1f 8b`).
* Lines are read with `fgets`/`seekgz_gets` into a 999-byte window. Any line
  whose length *including* the `\n` is ≥ 999 bytes, or which does not end in
  `\n` (including the last line of the file), is a fatal error: "The line
  width of the fasta file excessed 1000 bytes."
* `>` starts a header. The name is the rest of the line minus the `\n`; a `\r`
  is kept. With `simplify`, the name is cut at the first `|` or space.
* Sequence lines are uppercased with `toupper` (ASCII only) and concatenated
  without the `\n`; a `\r` is kept and counts towards the length.
* The MD5 (uppercase hex) is computed over the uppercased sequence bytes.
* Errors: a duplicate name, a transcript with an empty sequence, data before
  the first header. Names in these messages are printed byte for byte, as
  Rsubread's `printf()` does.
* `scanFasta()` (also inside `simReads()`) has the C code write its table to
  `./.Rsubread_sumfile_pid<PID>.faSummary` right after it opens the FASTA, and
  reads it back. In a working directory that is not writable, Rsubread prints
  "Error: cannot open the putput file" and R stops; `simreads sim` and
  `simreads scan` stop with that message at the same point.
* The line-width error only ends Rsubread's loop: the open transcript is then
  closed, so one without sequence yet prints a second error ("a transcript has no
  sequence"); otherwise the table is built and, unless quiet, the duplicate
  warning is printed (for the transcripts read so far). `simreads` prints the
  same lines.
* A directory opens with `fopen()` on Linux and reads as empty: `scanFasta()`
  gives an empty table, and `simReads()` then stops in `rmultinom()` (see
  `fa_empty`); `simreads scan` writes the header-only table and `simreads sim`
  refuses an empty FASTA.

### 3.1 Gzipped FASTA and the empty-line merge

Gzip input goes through Rsubread's own reader (`seekgz_*`, src/seek-zlib.c),
not through zlib's `gzgets`. `simreads` reproduces it step by step:

* Rsubread parses the gzip header itself (`seekgz_skip_gzfile_header`) and
  inflates raw deflate data with `inflate(..., Z_BLOCK)`.
* The decompressed text is cut into segments. A segment ends at the first
  deflate block end, or gzip member end, after which it holds at least 10,000
  bytes (`seekgz_load_1_block`). Deflate block boundaries are a property of
  the compressed bytes, so segmentation does not depend on the zlib build.
* `seekgz_gets` finds the end of the current line by a binary search over the
  segment's `\n` positions. **Upstream bug:** if the current line is empty
  (the read position is a `\n`) and the search probes exactly that position,
  it jumps to the top of its search window. The call then returns, as one
  "line", everything up to that `\n`, including other lines and headers.
  Usually the result is longer than 999 bytes and Rsubread stops with the
  line-width error. Otherwise the merged text becomes part of the sequence,
  `\n` bytes included. Example: `>a/ACGT×4/(empty)/ACGT/>b/GGGG/TTTT/CCCC`
  compressed with `gzip` gives one 39-byte transcript `a` in Rsubread, not two
  transcripts. Plain (uncompressed) files are read with `fgets` and are not
  affected.
* `simreads` reproduces this exactly (src/cio.rs, `SeekGz`). It was checked
  against Rsubread on 120 generated files (`tests/validation/make_gz_blank_fastas.py`)
  covering gzip -1/-6/-9, pigz, bgzip, multi-member files and extra block
  boundaries (`Z_FULL_FLUSH`). In 30 of the 38 files that Rsubread accepts
  (without name simplification), the merge changes the result.
* `seekgz_open()` loads segments until 300,000 bytes (or 15 segments) are in
  memory; an `inflate()` data error there makes the open fail: Rsubread prints
  two `ERR  INFLATINHG: ...` lines and "Error: cannot open the fasta file as
  input" (or "cannot open reference quality file"). `simreads` loads the same
  segments at open and prints the same lines (the numbers come from the same
  buffer arithmetic). A data error later in the file is refused with the same two
  lines and its own message.
* Rsubread reads a missing header or trailer byte as -1 and carries on, and
  never checks CRC32 or ISIZE: a trailer cut short, a header cut short after its
  FLG byte (an empty input if it is the first member), and bytes after a
  member that do not start a gzip header but inflate (Rsubread inflates them as raw
  deflate data after `inflateReset()`) to nothing, are read as Rsubread reads them:
  up to the end of the input (e.g. `XX` then a partial block), or up to the end of
  a deflate stream (e.g. `XX` then an empty final block), after which Rsubread reads
  a trailer and a header as after a member, so a member after it is read too. Refused:
  other data after a member (trailing garbage that inflates to text or to a data
  error: Rsubread then appends it, drops the last segment, reads freed memory, or,
  inside the first 300,000 bytes, fails the open), and a header cut short before FLG
  or inside FNAME/FCOMMENT (Rsubread never finishes reading it; refused at the open
  when it lies in the preloaded part, as Rsubread hangs there before parsing).

## 4. Quality reference file

* Read with `autozip_gets(fp, buf, 250)`: `fgets` returns at most 249
  bytes per call. A plain file's first call can return 2 extra bytes
  (`first_chars` quirk).
* Each chunk must have length `read.length + 1`, or `read.length` without a
  trailing `\n`. Otherwise: "all your quality strings must be N-byte long."
* A gzipped quality file cannot be used: `autozip_open` returns 1 for gzip
  input and `load_rand_quality_strings` treats every non-zero return as a
  failure to open (src/RsimReads.c). `simreads` reports this as an error.
* In Rsubread, both quality-file errors only print a message from C and
  return. `simReads()` does not raise an R error and returns the
  per-transcript table, but no FASTQ files are created (checked on Linux and
  macOS with Rsubread 2.28.0; see VALIDATION.md §6). `simreads` exits with
  status 1 instead, prints the same message and also creates no FASTQ files.
  This is the one place where `simreads` turns a silent missing output into
  a failure.
* The embedded references for 75 and 100 bp are byte-identical copies of
  Rsubread's `inst/qualf` files (MD5s in CREDITS.md).
* If the file holds zero strings, the quality is all `H` and no errors are
  simulated. That includes a directory given as the quality reference (`fopen`
  succeeds, then nothing can be read) and a 1-byte file (`autozip_open` reads
  two bytes to look for a gzip header and keeps them only if both exist).
* Rsubread prints its warning about replicate sequences while loading the
  FASTA, before it reads the quality file or opens the output files, so the
  warning also comes before those errors. `simreads` prints it at the same
  point relative to every other message.

## 5. Expression levels

* Rsubread takes a numeric vector in R. `simreads` takes a TSV of
  `transcript_id<TAB>value` (an optional header is allowed) and matches rows by
  ID. An empty field, `NA` or `NaN` becomes 0, as `simReads()` does with
  `expression.levels[is.na(expression.levels)] <- 0`.
* Values are parsed with a port of R's `R_strtod5` (src/main/util.c in
  R 4.6.2), which is what `read.delim(colClasses = "numeric")` uses.
  That parser accumulates digits in `long double` and is not correctly
  rounded. About 1 in 7,000 random decimal strings gives a different double
  than a correctly rounded parser, and a one-ulp difference in one expression
  value can change every read after it. The reference comparison therefore
  reads the same TSV in R with `read.delim`.
* Field parsing follows `scan()` (src/main/scan.c `fillBuffer`/`extractItem`):
  every space in a numeric field is dropped wherever it is (`"1 000"` is
  1000, `" N A "` is NA). An empty field, `NA` or `NaN` is NA. Anything else
  must parse with `R_strtod(NA = FALSE)`, followed only by white space
  (`"NAN"` and `"nan"` are NaN, which `simReads()` also sets to 0). A UTF-8
  byte-order mark at the start of the file is removed, as R does in a UTF-8
  locale. CRLF line ends are accepted. The field parser is tested against
  `read.delim` on 30,015 generated fields.
* An ID that is not in the FASTA, a duplicated ID, or a FASTA transcript with
  no row is an error.
* The table is `simreads`' own interface (R's `simReads()` takes a vector), and is
  stricter than the reference harness's `read.delim(fill = TRUE)`: a third
  column (even an empty one from a trailing tab), a line without a tab, a lone
  `\r` as a line end, an embedded NUL, and IDs `""`, `NA` or `NaN` meaning R's NA
  are refused or matched literally, where `read.delim()` would ignore, pad, split,
  cut or match them.

## 5a. Other arguments

* Numeric arguments (`--library-size`, `--read-length`, `--fragment-length-*`,
  `--strand-specific`) are read with the same `R_strtod` port as the expression
  levels (§5), so each is the double R's `as.numeric()` gives for that text, which
  is also the double of the same literal in R code. Rust's correctly rounded parser
  differs for about 1 in 8,000 decimals with many digits (`589.62660889`), and a
  one-ulp difference in `mean` or `sd` can change the fragment table. R's syntax
  applies: `Inf`, `NaN`, hex (`0x1p4`), leading white space and trailing white
  space (`isBlankString()`: in a UTF-8 locale also Unicode spaces such as U+3000)
  are accepted; `NA` is refused. Checked against 130,020 `as.numeric()` values (`ref_rmath.R`
  section 11, `cargo test literal_matches_as_numeric`).
* `library.size` and `read.length` are rounded with `as.integer(x + 0.5)`. A
  value that is NA after that (NaN, ±Inf, outside the int range) makes R's next
  `if()` stop with "missing value where TRUE/FALSE needed"; so does a NaN
  `fragment.length.min`, `max` or `mean`, each at the `if()` that first reads it
  (a `min` below `read.length` is reported before a NaN `max`). `simreads` gives
  the same message, with the argument in parentheses.
* `transcript.file` and `quality.reference` (when used) go through
  `.check_and_NormPath(mustWork = TRUE)`: `normalizePath()` (`path.expand()`,
  then `realpath()`) stops R with `path[1]="<expanded path>": <strerror>` for a
  path that does not resolve, at the point R reaches it (`transcript.file` before
  `scanFasta()`, `quality.reference` after the `strandSpecific` check);
  `output.prefix` is normalized without `mustWork`. Paths with a tab, `\026` or
  `\027`, or 990 characters or more after normalization, stop R with Rsubread's
  messages, and a normalized path that is not valid in the UTF-8 locale stops
  `nchar()` with "invalid multibyte string, element 1" before any of those checks
  can match (`grepl()` only warns on it). Validity and the character count are
  glibc's, which takes 5- and 6-byte forms and code points above U+10FFFF;
  `simreads` checks the same. The C code
  gets the normalized path, so its "cannot open reference quality file" message
  shows the absolute path, and an output prefix that does not exist yet is used
  expanded. `path.expand()` is R's: `~` and `~/...` use `$HOME` as a string (an
  empty HOME gives `/...`; an unset one the password database's), `~user/...` that
  user's home (`getpwnam()`), an unknown user nothing. Empty paths are passed on
  (`normalizePath("")` stops R; an empty `output.prefix` writes `_R1.fastq.gz`).
  Messages with a file name are written byte for byte. The `scan` subcommand
  normalizes its FASTA path as `scanFasta()` does.
* `--seed` is read as the reference reads it, `set.seed(as.integer(text))`: `1.9`
  is 1, `1e3` 1000, `0x10` 16; NA (out of range, -2147483648, text that is not a
  number) stops `set.seed()` with "supplied seed is not a valid integer".
* `fragment.length.min`/`max` may be fractional: R checks them as given
  (`min < read.length`, `min > max`), and `.simFragments()` then truncates them
  with `as.integer()`. A value that is NA after `as.integer()` (non-finite or
  outside the int range) makes `seq.int()` stop R with "'from' must be a
  finite number" (min) or "'to' must be a finite number" (max); `simreads`
  stops with the same message.
* Parameters for which `.simFragments()` produces NaN probabilities stop R in
  `rmultinom()` or `sample.int()` with "NA in probability vector":
  `fragment.length.sd` of 0, ±Inf or NaN, an infinite mean, an infinite
  expression level, or an `sd` so small that `exp(dgamma(...) - mean(...))`
  overflows (for example `sd <= 3.25` at mean 180). `simreads` reaches the
  same error by the same arithmetic. A negative `sd` works as its absolute
  value (it is squared), in both.
* Where a short transcript's row indexes `frag.len` past its end,
  `.simFragments()` gives NA fragment lengths and start positions, and
  `.C()` refuses them: "NAs in foreign function call (arg 6)". `simreads`
  stops with that message.
* Errors come in R's order: the expression table (the harness reads it with
  `read.delim()` before `simReads()` runs, so a missing or unreadable table,
  including a FIFO or `/dev/stdin`, is checked first), R-level checks, the
  paths, then `scanFasta()`, then
  `.simFragments()` and `.C()`'s argument check, and only then the C code,
  which reads the quality reference (so a bad quality file is reported only
  when everything before it succeeds).
* `strandSpecific` is accepted if it equals 0, 1 or 2 (`%in% c(0,1,2)`), so
  `1.0` and `-0` are valid.

## 6. Output

* `<prefix>_R1.fastq.gz`, plus `<prefix>_R2.fastq.gz` for paired-end.
* Reads are written in the order `read_pick_i = (start + i × 24537224085139) mod N`
  over the fragment table, which is sorted by transcript.
* Names: `@R%09llu` (the output index, starting at 0). With
  `truth.in.read.names`: `@R%09llu:<transcript>:<pos>` for single-end and
  `@R%09llu:<transcript>:<R1pos>:<R2pos>` for paired-end (1-based positions).
* Strand: `strandSpecific = 1` puts R1 at the 5' end, forward. `2` puts R1 at
  the 3' end, reverse-complemented. `0` picks at random per fragment. The
  reverse complement maps A↔T, C↔G, U→A and every other byte to `N`.
* Without a quality reference, every quality is `H` × read length.
* Rsubread opens R1 and then R2 before it checks either (R2 is created or
  truncated even if R1 fails), and prints "Error: cannot create the output file."
  `simreads` does the same, but then fails (exit 1) where `simReads()` returns its
  table without having written any read. A write error (disk full) is not checked
  by Rsubread, which leaves a truncated file and succeeds; `simreads` fails with
  "cannot write the output file".

## 7. Known upstream behaviours that are *not* emulated (fail loudly instead)

These are cases where Rsubread's behaviour is undefined, crashes, or depends on
R's coercion of the `.faSummary` table. `simreads` refuses them with an error
and does not guess:

* A transcript name that R's `read.delim` (with `sep="\t"`, `quote="\""`)
  would mangle or coerce. This covers any name containing `"`, a tab, `\r`
  (for example from CRLF files) or a line break (a header line `>` alone
  followed by another header gives the name `"\n>b"`; R crashes on it), a
  UTF-8 byte-order mark at the start of the first name (`read.delim()`'s data
  `scan()` drops it, so R looks for another name and crashes; `type.convert()`
  is checked on the name without it, as R sees it), and
  any set of names that `type.convert()` turns into a logical, integer, double
  or complex column. Rsubread then passes mangled or non-character names to C,
  which is undefined behaviour (R aborts in testing). For converted names this
  refusal comes where R reaches `.C()`: R's checks before it (quality reference,
  `.simFragments()`) still come first, and `.C()`'s own check of its 4th argument
  stops R with "NAs in foreign function call (arg 4)" (logical, integer),
  "NA/NaN/Inf in foreign function call (arg 4)" (double) or "complex NA/NaN/Inf
  in foreign function call (arg 4)" (complex) when a name converts to NA or a
  non-finite number. When the names pass and `.simFragments()` produced NA read
  positions, `.C()`'s check of its 6th argument ("NAs in foreign function call
  (arg 6)") stops R before C runs. `simreads` gives all of those messages.
  Otherwise R crashes in C, and `simreads` refuses. Which name sets are
  converted is decided by a literal port of `type.convert()`
  (src/rmath/typecvt.rs). The rules are subtle and depend on order: `{TRUE, 1}`
  and `{true, false}` stay text, while `{T, F}`, `{0x1p3, 1}` and `{" ", 1}` do
  not. The port is tested against R on 20,000 generated name sets. Example: the
  Ensembl yeast cDNA FASTA has a header containing `"`, so it is refused unless
  `--simplify-transcript-names` is used. Rsubread crashes on it.

  Two kinds of names that were refused before are emulated, because R handles
  them in a well-defined way (checked end to end against R 4.6.2):
  * A name `NA` among text names. R reads it as `NA_character_`, and `.C()`
    passes that to C as the string `"NA"`, so the output is the same as for
    any other name.
  * Names that are not UTF-8 (for example Latin-1 `tx\xe9`). In a UTF-8 locale
    `type.convert()` tests strings with `isBlankString()`, which decodes them
    with `mbrtowc()` and stops R with `invalid multibyte string at '<e9>tx'` at
    the first byte sequence it cannot decode. It decodes only as far as the
    first character that is not white space, and only the strings the
    type-guessing passes look at, so `{tx1, \xe9tx}` is fine while
    `{\xe9tx, tx1}` and `{1, \xe9}` stop R. R's message shows the rest of
    the string with undecodable bytes as `<xx>`, but decodes it with at most
    6 bytes (`MB_CUR_MAX`) less every byte written, and with glibc's state
    carried over, so a long rest reads like `<e9>abcde<66>ghij`; `simreads`
    reproduces that message byte for byte (including bytes glibc accepts
    that are not UTF-8, written raw to stderr). `simreads` ports this
    (src/rmath/mbcs.rs: glibc's UTF-8 decoder, which accepts the original 5-
    and 6-byte forms, and glibc's `iswspace`, under which U+3000 and U+2000–
    U+200A except U+2007 are blank, but U+00A0 and U+001C–U+001F are not) and
    fails with R's message. Tested against R on 40,000 more name sets (8,330
    of them with R's message compared byte for byte) and 4,966 expression
    fields with such bytes (`typecvt_mb.txt`, `typecvt_mbmsg.txt`,
    `numfield_mb.txt`).
* An empty transcript name (`>` alone): the simulator's error path continues
  with a half-loaded transcript table.
* NUL bytes in the FASTA or in the quality reference. In one contrived case, a
  quality file with `read.length = 1` and a NUL right after the first `\n`,
  Rsubread's behaviour is well defined, but `simreads` still refuses it.
* A quality reference whose last line has no trailing `\n` but exactly
  `read.length` bytes: upstream stores it without a NUL terminator, so it
  prints heap garbage. (If a later chunk of the file has the wrong length,
  Rsubread stops with "all your quality strings must be N-byte long" first,
  and so does `simreads`: for example 249-byte lines with `read.length = 249`,
  which `fgets` returns as 249 bytes and then `"\n"`.)
* Bytes ≥ 0x80 in a sequence, unless the reads are single-end with
  `strandSpecific = 1`. Rsubread's reverse complement looks bytes up in a
  table with a (signed) `char` index, which reads outside the table for them;
  single-end reads with `strandSpecific = 1` are never reverse-complemented,
  so those are emulated (tested end to end against R).
* `legacy = TRUE`, which `simreads` deliberately does not implement.
