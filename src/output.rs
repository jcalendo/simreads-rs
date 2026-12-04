//! FASTQ output: `<prefix>_R1.fastq.gz` (and `_R2`), the same file names as Rsubread.
//!
//! The generator's RNG is inherently serial, so one thread (the caller) replays it and
//! produces batches of compact read records in order. A pool of worker threads turns
//! each batch into FASTQ text and compresses it into an independent gzip member, and a
//! writer thread writes the members in batch order. The result is a standard
//! multi-member gzip file (as produced by pigz/bgzip): it decompresses to exactly the
//! same bytes as Rsubread's single-member file.

use anyhow::{Context, Result, anyhow};
use libdeflater::{CompressionLvl, Compressor};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, TrySendError, sync_channel};
use std::sync::{Arc, Mutex};

struct Job {
    seq: u64,
    r1: Vec<u8>,
    r2: Vec<u8>,
}

/// Where and how the FASTQ files are written.
pub struct OutputConfig<'a> {
    pub prefix: &'a Path,
    pub paired: bool,
    pub compress: bool,
    pub threads: usize,
    pub level: u32,
}

fn out_name(prefix: &Path, r: &str, compress: bool) -> PathBuf {
    let mut s = prefix.as_os_str().to_owned();
    s.push(format!("_{r}.{}", if compress { "fastq.gz" } else { "fastq" }));
    PathBuf::from(s)
}

/// One complete gzip member (libdeflate: whole-buffer deflate, faster than zlib at the
/// same level and ratio). Only the decompressed bytes are part of the fidelity contract.
/// `scratch` is reused across calls; the returned member is an exact-size copy, so queued
/// members do not each hold a worst-case-sized buffer.
fn gz_member(c: &mut Compressor, scratch: &mut Vec<u8>, data: &[u8]) -> Vec<u8> {
    if data.is_empty() {
        return Vec::new();
    }
    scratch.resize(c.gzip_compress_bound(data.len()), 0);
    let n = c
        .gzip_compress(data, scratch)
        .expect("output buffer sized by gzip_compress_bound");
    scratch[..n].to_vec()
}

/// Creates the output files, then runs `produce` on the calling thread. `produce` hands
/// batches, in output order, to the function it is given. Each batch is turned into R1
/// and R2 text by `format` (on `threads` workers; the buffers arrive empty), compressed
/// unless `compress` is off, and written in order. The calling thread also processes
/// batches when all workers are busy. Returns `produce`'s error, or else
/// the first write error.
pub fn write_fastq<B, P, F>(cfg: &OutputConfig, produce: P, format: F) -> Result<()>
where
    B: Send,
    P: FnOnce(&mut dyn FnMut(B) -> Result<()>) -> Result<()>,
    F: Fn(&B, &mut Vec<u8>, &mut Vec<u8>) + Sync,
{
    // Upstream gzopen()s R1 and then R2 before it checks either, so R2 is created (or
    // truncated) even when R1 cannot be; it then prints "Error: cannot create the output
    // file." (simReads() returns normally; simreads fails, see docs/FIDELITY.md §6).
    let open = |r: &str| -> Result<BufWriter<File>> {
        let p = out_name(cfg.prefix, r, cfg.compress);
        let f =
            File::create(&p).with_context(|| format!("Error: cannot create the output file. ('{}')", p.display()))?;
        Ok(BufWriter::with_capacity(1 << 20, f))
    };
    let f1 = open("R1");
    let f2 = if cfg.paired { Some(open("R2")) } else { None };
    let mut f1 = f1?;
    let mut f2 = f2.transpose()?;
    let n_workers = cfg.threads.max(1);
    let compress = cfg.compress;
    let level = if compress {
        CompressionLvl::new(cfg.level as i32).map_err(|_| anyhow!("invalid compression level {}", cfg.level))?
    } else {
        CompressionLvl::default()
    };

    std::thread::scope(|sc| -> Result<()> {
        let (job_tx, job_rx) = sync_channel::<(u64, B)>(n_workers * 2);
        let (done_tx, done_rx) = sync_channel::<Job>(n_workers * 2);
        // Owned by the workers only: once they have all stopped, `send` fails instead of blocking.
        let job_rx = Arc::new(Mutex::new(job_rx));
        let format = &format;
        for _ in 0..n_workers {
            let dtx = done_tx.clone();
            let job_rx = Arc::clone(&job_rx);
            std::thread::Builder::new()
                .name("fastq-worker".into())
                .spawn_scoped(sc, move || {
                    let mut w = Worker::new(level, compress);
                    loop {
                        let batch = { job_rx.lock().unwrap().recv() };
                        let Ok((seq, batch)) = batch else { break };
                        if dtx.send(w.run(format, seq, batch)).is_err() {
                            break;
                        }
                    }
                })
                .expect("spawn worker thread");
        }
        drop(job_rx);
        let writer = std::thread::Builder::new()
            .name("fastq-writer".into())
            .spawn_scoped(sc, move || -> Result<()> {
                let w = || -> Result<()> {
                    write_in_order(done_rx, &mut f1, f2.as_mut())?;
                    f1.flush()?;
                    if let Some(f) = f2.as_mut() {
                        f.flush()?;
                    }
                    Ok(())
                };
                // Rsubread does not check gzwrite(): it leaves a truncated file and succeeds
                w().context("Error: cannot write the output file (Rsubread ignores this and leaves a truncated file)")
            })
            .expect("spawn writer thread");
        // When every worker is busy and the queue is full, the producing thread processes
        // the batch itself instead of waiting.
        let mut own = Worker::new(level, compress);
        let mut seq = 0u64;
        let mut stopped = false;
        let produced = produce(&mut |b: B| {
            let sent = match job_tx.try_send((seq, b)) {
                Ok(()) => true,
                Err(TrySendError::Full((s, b))) => done_tx.send(own.run(format, s, b)).is_ok(),
                Err(TrySendError::Disconnected(_)) => false,
            };
            if !sent {
                // The writer failed (and so every worker stopped): its error is reported below.
                stopped = true;
                return Err(anyhow!("output writer stopped unexpectedly"));
            }
            seq += 1;
            Ok(())
        });
        drop((job_tx, done_tx));
        let written = writer.join().unwrap_or_else(|_| Err(anyhow!("output writer panicked")));
        if stopped {
            written.and(produced)
        } else {
            produced.and(written)
        }
    })
}

/// Turns batches into finished output: FASTQ text, then a gzip member per file.
struct Worker {
    c: Option<Compressor>,
    scratch: Vec<u8>,
    t1: Vec<u8>,
    t2: Vec<u8>,
}

impl Worker {
    fn new(level: CompressionLvl, compress: bool) -> Worker {
        Worker {
            c: compress.then(|| Compressor::new(level)),
            scratch: Vec::new(),
            t1: Vec::new(),
            t2: Vec::new(),
        }
    }

    fn run<B, F: Fn(&B, &mut Vec<u8>, &mut Vec<u8>)>(&mut self, format: &F, seq: u64, batch: B) -> Job {
        self.t1.clear();
        self.t2.clear();
        format(&batch, &mut self.t1, &mut self.t2);
        drop(batch);
        match self.c.as_mut() {
            Some(c) => Job {
                seq,
                r1: gz_member(c, &mut self.scratch, &self.t1),
                r2: gz_member(c, &mut self.scratch, &self.t2),
            },
            None => {
                let (c1, c2) = (self.t1.capacity(), self.t2.capacity());
                Job {
                    seq,
                    r1: std::mem::replace(&mut self.t1, Vec::with_capacity(c1)),
                    r2: std::mem::replace(&mut self.t2, Vec::with_capacity(c2)),
                }
            }
        }
    }
}

fn write_in_order(rx: Receiver<Job>, f1: &mut BufWriter<File>, mut f2: Option<&mut BufWriter<File>>) -> Result<()> {
    let mut pending: BTreeMap<u64, Job> = BTreeMap::new();
    let mut next = 0u64;
    for job in rx {
        pending.insert(job.seq, job);
        while let Some(j) = pending.remove(&next) {
            f1.write_all(&j.r1)?;
            if let Some(f) = f2.as_deref_mut() {
                f.write_all(&j.r2)?;
            }
            next += 1;
        }
    }
    if !pending.is_empty() {
        return Err(anyhow!("internal: output chunks missing"));
    }
    Ok(())
}
