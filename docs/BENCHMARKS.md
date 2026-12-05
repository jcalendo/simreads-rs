# Benchmarks

Wall-clock time and peak memory of `Rsubread::simReads()` and `simreads sim`
on the same inputs. Before a time was recorded, every `simreads` run was
checked to produce exactly R's decompressed output.

## Setup

* **Machine:** laptop, Intel Core i7-1360P (4 performance + 8 efficiency cores,
  16 threads), 62 GB RAM, Pop!_OS 24.04, CPU governor `performance`.
* **Software:** R 4.6.2 with Rsubread 2.28.0; `simreads` 0.1.0 built with
  rustc 1.100.1 (`cargo build --release`).
* **Data:**
  * GENCODE v50 human transcripts: 670,670 transcripts, 1.58 GB uncompressed.
  * Ensembl *S. cerevisiae* R64-1-1 cDNA: 6,612 transcripts.

  Both are gzipped and run with `--simplify-transcript-names`. Expression
  levels are log-normal (see VALIDATION.md).
* **Settings:** paired-end, 75 bp, default fragment model and sequencing
  errors, seed 1.
* **Commands:** `tests/validation/bench.sh OUTDIR FASTA EXPR LIBSIZE --paired-end --simplify-transcript-names`.
  R runs once, with R's start-up included. Each `simreads` setting runs three
  times and the median is reported.
* **`simreads` setting:** 6 threads, gzip level 6 (the default when these runs
  were made; the default is now level 5, see the macOS section).

## Results

| Data | Library | R `simReads` | simreads (defaults) | Speed-up |
|---|---|---|---|---|
| yeast | 1M pairs | 21.8 s, 204 MB | 2.17 s, 221 MB | 10× |
| GENCODE | 1M pairs | 51.0 s, 3.1 GB | 5.62 s, 1.7 GB | 9× |
| GENCODE | 10M pairs | 251.8 s, 3.5 GB | 23.8 s, 1.8 GB | 10.6× |

### Threads and compression level

Times are the median of 3 runs. Sizes are R1 and R2 together; the
decompressed output is the same at every level.

| Data | 1 thread, lvl 6 | 6 threads, lvl 6 | 16 threads, lvl 6 | 6 threads, lvl 1 | 16 threads, lvl 1 | uncompressed |
|---|---|---|---|---|---|---|
| yeast, 1M pairs | 7.62 s | 2.17 s | 1.87 s | 1.12 s | 1.14 s | 1.09 s |
| GENCODE, 1M pairs | 12.49 s | 5.62 s | 5.10 s | 4.85 s | 4.66 s | 4.81 s |
| GENCODE, 10M pairs | 80.0 s | 23.8 s | 23.5 s | 16.2 s | 15.9 s | 15.7 s |
| size, GENCODE 10M | 1.14 GB | 1.14 GB | 1.14 GB | 1.87 GB | 1.87 GB | 3.32 GB |

## Where the time goes

* **Loading the FASTA.** About 3.5 s for GENCODE, bound by single-threaded
  inflate of the gzip file. Decompression runs in its own thread, overlapped
  with parsing. Rsubread's gzip reader has to be reproduced block by block
  (FIDELITY.md §3.1), and a single deflate stream cannot be decompressed in
  parallel.
* **Generating reads.** About 1 s per million pairs, in one thread.
  Rsubread's random-number generator (`myrand`) is sequential and has no
  jump-ahead, so reads cannot be generated in parallel and still match.
* **Compression.** At level 6, compression dominates with few
  threads. From about 6 threads on, read generation is the limit. At level 1,
  compression is almost free and the files are 64% larger.

Memory is mostly the transcript sequences (1.58 GB for GENCODE) plus about 12
bytes per fragment.

## Linux x86_64, re-measured (2026-12-04, commit `d38dfd8`)

Measured on the laptop from "Setup" above, on an otherwise idle machine,
after the performance and compatibility work on branch `perf-and-compat`. The
tables above that section are older (zlib compression, single-threaded read
formatting) and are kept for the record.

**Correctness.** Before these timings, every R suite passed at `d38dfd8`
(VALIDATION.md §7). `golden.sh` against `76e2cfb`, the last commit on `main`,
made 118 comparisons:
- all 29 simulation cases were identical;
- 57 of the 89 `scan` comparisons were identical.

The 32 that differ are `scan` runs of the 16 new edge files, each plain and
with `--simplify-transcript-names`. Their behaviour changed on purpose, and
each matches R in the scan-edge suite. The `bench.sh` logs report the build as
`d38dfd8-dirty`: the uncommitted changes were documentation only.

### R vs simreads (`bench.sh`, 1M pairs, 75 bp)

R runs once; each `simreads` setting is the median of 3 runs. Every `simreads`
output was checked against R's decompressed output.

| Setting | yeast | GENCODE |
|---|---|---|
| R `simReads` | 24.12 s, 203 MB | 55.24 s, 3.10 GB |
| 6 threads, level 5 (default) | 1.09 s, 128 MB (22×) | 2.49 s, 1.67 GB (22×) |
| 6 threads, level 6 | 1.53 s | 2.96 s |
| 1 thread, level 6 | 3.44 s, 67 MB | 4.75 s |
| 16 threads, level 6 | 1.35 s | 2.94 s |
| 6 threads, level 1 | 0.91 s | 2.41 s |
| 16 threads, level 1 | 0.89 s | 2.43 s |
| uncompressed | 0.85 s | 2.16 s |

Output sizes (R1 + R2, yeast): 115.3 MB at level 5, 113.1 MB at level 6,
123.9 MB at level 1, 332.0 MB uncompressed.

### This branch vs `main` (`perf_ab.sh`, 5 runs each, interleaved)

`main` is `76e2cfb`, which already has the macOS-section performance work.
Paired-end, 75 bp, seed 1, `--simplify-transcript-names` (the `scan` row is a
plain `simreads scan --quiet`). Medians of 5 runs. Both binaries are whole
branch heads, so the differences include the compatibility commits as well as
the performance ones.

| Case | `main` | `d38dfd8` | Change |
|---|---|---|---|
| yeast, 1M pairs, defaults | 1.11 s | 1.11 s | 0% |
| GENCODE, 10M pairs, defaults | 13.28 s | 12.94 s | −3% |
| GENCODE, 10M pairs, uncompressed | 9.71 s | 9.49 s | −2% |
| GENCODE, 1M pairs, 1 thread, level 1 | 4.68 s | 2.62 s | −44% |
| `scan`, GENCODE | 3.59 s | 1.35 s | −62% |

Peak memory at `d38dfd8` (`perf.sh`):
- yeast 1M: 131 MB;
- GENCODE 10M: 1.81 GB;
- GENCODE 10M uncompressed: 1.83 GB;
- `scan` GENCODE: 343 MB.

The branch's performance commits (CHANGELOG.md):
- MD5s for `scan` and for the replicate warning are computed on worker threads;
- FASTA lines are parsed without copies, with one name index;
- an exact fast path for the long-double division;
- the summary table is written without `format!`;
- large buffers are left to the OS at exit.

They mostly help where loading and hashing are not hidden behind compression
on other threads: `scan`, which has no read loop, and single-threaded runs.
Multi-threaded simulations are bound by the serial `myrand` loop or by
compression, and change by 0–3%.

### Where the time goes now (samply, GENCODE 10M pairs)

`tests/validation/profile_report.py` summarizes a `samply` profile per thread
and per function. The profiles are of `cargo build --profile profiling` at
`d38dfd8`.

* **Uncompressed:** 18.0 CPU-s in total (the unprofiled run takes 9.5 s wall,
  `perf_ab.sh`). The main thread uses
  10.2 CPU-s:
  - 8.4 s in `produce_batches`, the serial replay of Rsubread's `myrand`
    (inlined), plus 0.56 s in `long_random_val`;
  - about 1 s loading the FASTA, which overlaps with the inflate thread
    (1.0 CPU-s) and the 6 MD5 threads (3.2 CPU-s together).

  Formatting the reads takes 6 × 0.4 CPU-s on the worker threads, and writing
  them 0.7 CPU-s.
* **Default level 5:** 77.7 CPU-s in total. libdeflate compression
  (`deflate_compress_lazy` and `deflate_flush_block`) takes 61 CPU-s, spread
  over the 6 workers (10.1 CPU-s each). The main thread's 12.2 CPU-s is the
  serial `myrand` chain plus FASTA loading. With 6 workers, compression and the
  chain take about the same wall time.

The serial `myrand` chain is a single dependent sequence. For 10M pairs it is
roughly 1.5×10⁹ draws, an estimate carried over from the macOS analysis, not
counted here. With 8.4 s in `produce_batches`, that is about 5–6 ns per draw. It cannot be split across
threads without changing the output (it has no jump-ahead), so it is the
floor for uncompressed and low-level runs.

## macOS x86_64, after the 2026-12 performance work

These numbers come from a second machine and reflect the code from commit
`d085b30` on. For current Linux numbers see the section above.

* **Machine:** desktop, Intel Core i5-9600K (6 cores, 6 threads), 32 GB RAM,
  macOS 15.8.3. R 4.6.2 with Rsubread 2.28.0; rustc 1.100.1.
* **Correctness:** at `d085b30` the full differential suite (grid, real data
  including GENCODE 10M pairs, gzip corpus, extras, quality references) passed
  against R on this machine. Each change was also checked with `golden.sh`
  (old and new binaries on 86 cases, byte-identical outputs).

### R vs simreads (`bench.sh`, yeast, 1M pairs, 75 bp)

Every simreads output was checked to match R's decompressed output.

| Setting | Time | Peak RSS | Size (R1+R2) |
|---|---|---|---|
| R `simReads` | 40.9 s | 272 MB | |
| 6 threads, level 5 (default) | 1.17 s | 144 MB | 115.3 MB |
| 6 threads, level 6 | 1.64 s | 146 MB | 113.1 MB |
| 1 thread, level 6 | 4.28 s | 88 MB | 113.1 MB |
| 16 threads, level 6 | 1.66 s | 278 MB | 113.1 MB |
| 6 threads, level 1 | 0.95 s | 137 MB | 123.9 MB |
| uncompressed | 0.95 s | 196 MB | 332.0 MB |

### Before and after (`perf.sh`)

`571755f` is the code before the performance work. The figures are medians of
3 runs, with the two binaries alternated. Paired-end, 75 bp, seed 1,
`--simplify-transcript-names`.

| Case | Before | After | Change |
|---|---|---|---|
| yeast, 1M pairs, defaults | 2.29 s, 255 MB | 1.89 s, 151 MB | −17% |
| GENCODE, 10M pairs, defaults | 26.10 s, 2.13 GB | 17.83 s, 1.83 GB | −32% |
| GENCODE, 10M pairs, uncompressed | 20.52 s | 11.95 s | −42% |
| GENCODE, 1M pairs, 1 thread, level 1 | 9.05 s | 6.12 s | −32% |
| `scan`, GENCODE | 6.75 s | 5.65 s | −16% |

Main changes, in commit order:

* gzip members are compressed with libdeflate instead of zlib-rs.
* Upcoming reads are prefetched, and the pick loop no longer divides per read.
* Transcripts are hashed (MD5) in the background.
* The gzip reader finds line ends in O(1).
* `R_strtod` has a fast path for exact integers.
* The non-ASCII check of the sequence buffer works a word at a time.
* Read generation is split in two: one thread replays `myrand` and records
  only its decisions, and worker threads write and compress the FASTQ.
* `myrand`'s `seed % 104729` uses an exact direct remainder (Lemire et al.).
* The expression file is parsed while the FASTA loads.

Where the time goes now:

* **Level 6:** limited by compression. libdeflate level 6 takes about 80% of
  all CPU time.
* **Uncompressed or level 1:** limited by the serial `myrand` pass (about 1.5×10⁹
  draws for 10M 75-bp pairs, one dependent chain), plus single-threaded
  inflate of the FASTA and R's serial fragment draws.

### Default compression level 5

libdeflate level 5 gives files the same size as Rsubread's zlib level 6:

* yeast R1: 57.97 MB vs 57.77 MB;
* GENCODE 1M pairs, R1+R2: 115.7 MB vs 115.4 MB, about +0.3% (level 6 gives
  114.0 MB);
* about 30% less compression CPU time.

The default is therefore level 5. The decompressed output is the same at every
level.

| Case (median of 3) | Level 6 | Level 5 (default) |
|---|---|---|
| GENCODE, 10M pairs, 6 threads | 18.46 s | 14.12 s |

Before the performance work (`571755f`, zlib level 6), this case took 26.10 s.
