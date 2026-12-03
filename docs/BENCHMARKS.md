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
* **Default `simreads` setting:** 6 threads, gzip level 6, as Rsubread uses.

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
* **Compression.** At the default level 6, compression dominates with few
  threads. From about 6 threads on, read generation is the limit. At level 1,
  compression is almost free and the files are 64% larger.

Memory is mostly the transcript sequences (1.58 GB for GENCODE) plus about 12
bytes per fragment.
