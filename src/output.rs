//! FASTQ output: `<prefix>_R1.fastq.gz` (and `_R2`), the same file names as Rsubread.
//!
//! Reads come in one sequential stream, because the generator's RNG is
//! inherently serial. The text is cut into fixed-size chunks at fragment
//! boundaries. A pool of worker threads compresses each chunk into an
//! independent gzip member, and a writer thread writes the members in order.
//! The result is a standard multi-member gzip file (as produced by pigz/bgzip):
//! it decompresses to exactly the same bytes as Rsubread's single-member file.

use anyhow::{Context, Result, anyhow};
use libdeflater::{CompressionLvl, Compressor};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

const CHUNK: usize = 4 << 20;

struct Job {
    seq: u64,
    r1: Vec<u8>,
    r2: Vec<u8>,
}

pub struct FastqOutput {
    buf1: Vec<u8>,
    buf2: Vec<u8>,
    seq: u64,
    tx: Option<SyncSender<Job>>,
    workers: Vec<JoinHandle<()>>,
    writer: Option<JoinHandle<Result<()>>>,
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

impl FastqOutput {
    pub fn create(prefix: &Path, paired: bool, compress: bool, threads: usize, level: u32) -> Result<Self> {
        let open = |r: &str| -> Result<BufWriter<File>> {
            let p = out_name(prefix, r, compress);
            let f =
                File::create(&p).with_context(|| format!("Error: cannot create the output file '{}'", p.display()))?;
            Ok(BufWriter::with_capacity(1 << 20, f))
        };
        let mut f1 = open("R1")?;
        let mut f2 = if paired { Some(open("R2")?) } else { None };

        let n_workers = if compress { threads.max(1) } else { 0 };
        let (job_tx, job_rx) = sync_channel::<Job>(n_workers.max(1) * 2);
        let (done_tx, done_rx) = sync_channel::<Job>(n_workers.max(1) * 2);
        let mut workers = Vec::new();
        if compress {
            let job_rx = Arc::new(Mutex::new(job_rx));
            for _ in 0..n_workers {
                let rx = Arc::clone(&job_rx);
                let dtx = done_tx.clone();
                workers.push(std::thread::spawn(move || {
                    let mut c = Compressor::new(CompressionLvl::new(level as i32).expect("level checked by the CLI"));
                    let mut scratch = Vec::new();
                    loop {
                        let job = {
                            let guard = rx.lock().unwrap();
                            guard.recv()
                        };
                        let Ok(job) = job else { break };
                        let r1 = gz_member(&mut c, &mut scratch, &job.r1);
                        let r2 = gz_member(&mut c, &mut scratch, &job.r2);
                        if dtx.send(Job { seq: job.seq, r1, r2 }).is_err() {
                            break;
                        }
                    }
                }));
            }
            drop(done_tx);
        } else {
            // No compression: pass chunks straight to the writer.
            let dtx = done_tx;
            workers.push(std::thread::spawn(move || {
                while let Ok(job) = job_rx.recv() {
                    if dtx.send(job).is_err() {
                        break;
                    }
                }
            }));
        }
        let writer = std::thread::spawn(move || -> Result<()> {
            write_in_order(done_rx, &mut f1, f2.as_mut())?;
            f1.flush()?;
            if let Some(f) = f2.as_mut() {
                f.flush()?;
            }
            Ok(())
        });
        Ok(FastqOutput {
            buf1: Vec::with_capacity(CHUNK + 4096),
            buf2: Vec::with_capacity(if paired { CHUNK + 4096 } else { 0 }),
            seq: 0,
            tx: Some(job_tx),
            workers,
            writer: Some(writer),
        })
    }

    #[inline]
    pub fn push(&mut self, r1: &[u8], r2: &[u8]) -> Result<()> {
        self.buf1.extend_from_slice(r1);
        self.buf2.extend_from_slice(r2);
        if self.buf1.len() >= CHUNK {
            self.flush_chunk()?;
        }
        Ok(())
    }

    fn flush_chunk(&mut self) -> Result<()> {
        if self.buf1.is_empty() && self.buf2.is_empty() {
            return Ok(());
        }
        let cap2 = self.buf2.capacity();
        let job = Job {
            seq: self.seq,
            r1: std::mem::replace(&mut self.buf1, Vec::with_capacity(CHUNK + 4096)),
            r2: std::mem::replace(&mut self.buf2, Vec::with_capacity(cap2)),
        };
        self.seq += 1;
        self.tx.as_ref().unwrap().send(job).map_err(|_| self.writer_error())
    }

    fn writer_error(&mut self) -> anyhow::Error {
        match self.writer.take().map(|h| h.join()) {
            Some(Ok(Err(e))) => e,
            _ => anyhow!("output writer stopped unexpectedly"),
        }
    }

    pub fn finish(mut self) -> Result<()> {
        self.flush_chunk()?;
        drop(self.tx.take());
        for w in self.workers.drain(..) {
            w.join().map_err(|_| anyhow!("compression worker panicked"))?;
        }
        match self.writer.take().unwrap().join() {
            Ok(r) => r,
            Err(_) => Err(anyhow!("output writer panicked")),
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
