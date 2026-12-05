//! FASTA parsing that emulates Rsubread exactly.
//!
//! * `scan_fasta` reproduces `grc_summary_fasta()` (Rsubread src/gen_rand_reads.c:475-620),
//!   which backs `scanFasta()`.
//! * `load_fasta` reproduces the transcript-loading part of `init_grc_by_file()`
//!   (src/RsimReads.c:117-266). Inputs on which upstream has undefined
//!   behaviour are rejected loudly.

use crate::cio::{AutozipReader, check_no_nul};
use anyhow::{Result, bail};
use md5::{Digest, Md5};
use rustc_hash::{FxHashMap, FxHashSet};
use std::io::Write;
use std::path::Path;
use std::sync::{Arc, OnceLock};

/// `TRANSCRIPT_FASTA_LINE_WIDTH` in Rsubread.
const LINE_WIDTH: usize = 1000;

/// Rsubread's line-width error. `grc_summary_fasta()` only leaves its loop on it, so the
/// code after the loop still runs: [`scan_fasta`] counts the duplicate sequences among the
/// transcripts read so far (for the warning `scan` prints after the error unless quiet).
#[derive(Debug)]
pub struct LineWidthError {
    pub duplicates: usize,
}

impl std::fmt::Display for LineWidthError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Error: The line width of the fasta file excessed {LINE_WIDTH} bytes. \
             (Rsubread requires every FASTA line, including the last, to end with a newline and be at most 997 characters long.)"
        )
    }
}

impl std::error::Error for LineWidthError {}

fn line_width_error() -> anyhow::Error {
    LineWidthError { duplicates: 0 }.into()
}

/// `scanFasta()` has Rsubread's C code write its summary to
/// `./.Rsubread_sumfile_pid<PID>.faSummary`, right after it opens the FASTA, and reads it
/// back: where it cannot be created (a working directory that is not writable, or was
/// deleted) the C code prints "cannot open the putput file" and `read.delim()` stops R.
fn summary_file_writable() -> Result<()> {
    // fopen(name, "w") as the C code does (then removed, as scanFasta() does), so that
    // every reason it fails (permissions, a deleted directory, ...) is the same
    let name = format!(".Rsubread_sumfile_pid{}.faSummary", std::process::id());
    let created = std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(true)
        .open(&name);
    if created.is_ok() {
        let _ = std::fs::remove_file(&name);
    } else {
        bail!(
            "Error: cannot open the putput file (scanFasta() writes its summary table to the working directory, \
             which is not writable; R then stops in read.delim())"
        );
    }
    Ok(())
}

/// After the line-width error, upstream closes the open transcript: one without sequence
/// prints a second error.
fn no_sequence_after_line_width(name: &[u8]) -> anyhow::Error {
    crate::cio::raw_message(
        &format!(
            "{}\nError: a transcript has no sequence: '",
            LineWidthError { duplicates: 0 }
        ),
        name,
        "'",
    )
}

/// Name of a header line `line` (which includes the trailing `\n`), as Rsubread derives it.
fn header_name(line: &[u8], simplify: bool) -> &[u8] {
    let body = &line[1..line.len() - 1];
    if simplify {
        // for(xx=1; xx<rlength-1; xx++) if(c=='|' || c==' ') c=0;  then strcpy from +1
        if let Some(p) = body.iter().position(|&c| c == b'|' || c == b' ') {
            return &body[..p];
        }
    }
    body
}

/// `"%02X"` of each byte, as upstream writes MD5s.
fn hex_upper(d: &[u8; 16]) -> [u8; 32] {
    const HEX: &[u8; 16] = b"0123456789ABCDEF";
    let mut s = [0u8; 32];
    for (i, b) in d.iter().enumerate() {
        s[2 * i] = HEX[(b >> 4) as usize];
        s[2 * i + 1] = HEX[(b & 15) as usize];
    }
    s
}

#[derive(Debug, Clone)]
pub struct SummaryRow {
    pub name: Vec<u8>,
    pub length: i64,
    pub md5: [u8; 16],
}

/// Sequence bytes of whole transcripts, hashed together by one worker.
struct HashBatch {
    first_row: usize,
    data: Vec<u8>,
    /// End offset in `data` of each transcript.
    ends: Vec<usize>,
}

/// About this many sequence bytes go to a hashing worker at a time.
const HASH_BATCH_BYTES: usize = 8 << 20;

/// Reproduces `grc_summary_fasta()`. Returns the rows in input order.
///
/// The parse runs on this thread exactly as upstream's loop does (so errors come in the
/// same order); the MD5s of finished transcripts are computed on worker threads.
pub fn scan_fasta(path: &Path, simplify: bool) -> Result<Vec<SummaryRow>> {
    let mut rd = AutozipReader::open(path)
        .map_err(|e| crate::cio::open_error(e, "Error: cannot open the fasta file as input".into()))?;
    summary_file_writable()?;
    let workers = std::thread::available_parallelism().map_or(2, |n| n.get()).clamp(2, 9) - 1;
    let (job_tx, job_rx) = std::sync::mpsc::sync_channel::<HashBatch>(workers * 2);
    let job_rx = std::sync::Mutex::new(job_rx);
    let (res_tx, res_rx) = std::sync::mpsc::channel::<(HashBatch, Vec<[u8; 16]>)>();
    std::thread::scope(|sc| -> Result<Vec<SummaryRow>> {
        for _ in 0..workers {
            let (job_rx, res_tx) = (&job_rx, res_tx.clone());
            std::thread::Builder::new()
                .name("scan-md5".into())
                .spawn_scoped(sc, move || {
                    loop {
                        let job = { job_rx.lock().unwrap().recv() };
                        let Ok(job) = job else { break };
                        let mut lo = 0;
                        let d = job
                            .ends
                            .iter()
                            .map(|&e| {
                                let h = Md5::digest(&job.data[lo..e]).into();
                                lo = e;
                                h
                            })
                            .collect();
                        if res_tx.send((job, d)).is_err() {
                            break;
                        }
                    }
                })
                .expect("spawn scan-md5 thread");
        }
        drop(res_tx);
        let mut free: Vec<HashBatch> = Vec::new();
        let mut rows = Vec::new();
        let assign = |rows: &mut Vec<SummaryRow>, free: &mut Vec<HashBatch>, (b, d): (HashBatch, Vec<[u8; 16]>)| {
            for (k, h) in d.into_iter().enumerate() {
                rows[b.first_row + k].md5 = h;
            }
            free.push(b);
        };
        let new_batch = |free: &mut Vec<HashBatch>, first_row: usize| {
            let mut b = free.pop().unwrap_or_else(|| HashBatch {
                first_row: 0,
                data: Vec::with_capacity(HASH_BATCH_BYTES + LINE_WIDTH),
                ends: Vec::new(),
            });
            b.first_row = first_row;
            b.data.clear();
            b.ends.clear();
            b
        };
        let mut batch = new_batch(&mut free, 0);
        let parsed = scan_lines(&mut rd, simplify, &mut rows, |rows, body| {
            match body {
                Some(bytes) => batch.data.extend_from_slice(bytes),
                None => {
                    // a transcript (the last row) is complete
                    batch.ends.push(batch.data.len());
                    if batch.data.len() >= HASH_BATCH_BYTES {
                        while let Ok(r) = res_rx.try_recv() {
                            assign(rows, &mut free, r);
                        }
                        let next = new_batch(&mut free, rows.len());
                        job_tx
                            .send(std::mem::replace(&mut batch, next))
                            .expect("scan-md5 workers stopped");
                    }
                }
            }
        });
        if !batch.ends.is_empty() {
            job_tx.send(batch).expect("scan-md5 workers stopped");
        }
        drop(job_tx);
        for r in res_rx.iter() {
            assign(&mut rows, &mut free, r);
        }
        if let Err(e) = parsed {
            if e.is::<LineWidthError>() {
                let duplicates = write_summary(&rows, &mut std::io::sink())?;
                return Err(LineWidthError { duplicates }.into());
            }
            return Err(e);
        }
        Ok(rows)
    })
}

/// Upstream's line loop of `grc_summary_fasta()`. Pushes a row (with an MD5 to be filled
/// in) for each transcript; `seq(rows, Some(bytes))` receives the uppercased sequence bytes
/// of the open transcript, `seq(rows, None)` follows each pushed row.
fn scan_lines(
    rd: &mut AutozipReader,
    simplify: bool,
    rows: &mut Vec<SummaryRow>,
    mut seq: impl FnMut(&mut Vec<SummaryRow>, Option<&[u8]>),
) -> Result<()> {
    let mut names: FxHashMap<Vec<u8>, ()> = FxHashMap::default();
    let mut seq_name: Option<Vec<u8>> = None;
    let mut seq_len: i64 = 0;
    let mut line = Vec::with_capacity(LINE_WIDTH);
    fn finish(
        rows: &mut Vec<SummaryRow>,
        name: Vec<u8>,
        seq_len: i64,
        seq: &mut impl FnMut(&mut Vec<SummaryRow>, Option<&[u8]>),
    ) -> Result<()> {
        if seq_len < 1 {
            return Err(crate::cio::raw_message(
                "Error: a transcript has no sequence: '",
                &name,
                "'",
            ));
        }
        rows.push(SummaryRow {
            name,
            length: seq_len,
            md5: [0; 16],
        });
        seq(rows, None);
        Ok(())
    }
    let mut upper = Vec::with_capacity(LINE_WIDTH);
    loop {
        let done = rd.gets_with(LINE_WIDTH - 1, &mut line, |line, r, may_nul| -> Result<bool> {
            if r < 1 {
                return Ok(true);
            }
            if may_nul {
                check_no_nul(line, "the FASTA file")?;
            }
            if r >= LINE_WIDTH - 1 || line[r - 1] != b'\n' {
                return Err(match seq_name.take() {
                    Some(name) if seq_len < 1 => no_sequence_after_line_width(&name),
                    Some(name) => {
                        finish(rows, name, seq_len, &mut seq)?;
                        line_width_error()
                    }
                    None => line_width_error(),
                });
            }
            if line[0] == b'>' {
                if let Some(name) = seq_name.take() {
                    finish(rows, name, seq_len, &mut seq)?;
                    seq_len = 0;
                }
                let name = header_name(line, simplify).to_vec();
                if names.contains_key(&name) {
                    return Err(crate::cio::raw_message(
                        "Error: duplicate sequence name was found : '",
                        &name,
                        "'.",
                    ));
                }
                names.insert(name.clone(), ());
                seq_name = Some(name);
            } else {
                // Sequence line. Note: upstream does this even before the first header; those
                // bytes then count towards the first transcript's length (seq_len is not reset
                // at the first header) but not its MD5 (the MD5 context is reset at every
                // header). Reproduced.
                if seq_name.is_some() {
                    upper.clear();
                    upper.extend_from_slice(&line[..r - 1]);
                    upper.make_ascii_uppercase();
                    seq(rows, Some(&upper));
                }
                seq_len += (r - 1) as i64;
            }
            Ok(false)
        })?;
        if done {
            break;
        }
    }
    if let Some(name) = seq_name.take() {
        finish(rows, name, seq_len, &mut seq)?;
    }
    Ok(())
}

/// Writes the `.faSummary` table byte-for-byte as upstream does, and returns
/// the number of transcripts whose sequence occurs more than once (for the warning).
pub fn write_summary<W: Write>(rows: &[SummaryRow], out: &mut W) -> Result<usize> {
    let mut occ: FxHashMap<[u8; 16], i64> = FxHashMap::default();
    occ.reserve(rows.len());
    for r in rows {
        *occ.entry(r.md5).or_insert(0) += 1;
    }
    out.write_all(b"TranscriptID\tLength\tMD5\tUnique\tOccurrence\tDuplicated\n")?;
    let mut seen: FxHashSet<[u8; 16]> = FxHashSet::default();
    seen.reserve(rows.len());
    let mut total_rep = 0usize;
    let mut ib = itoa::Buffer::new();
    for r in rows {
        let rep = occ[&r.md5];
        if rep > 1 {
            total_rep += 1;
        }
        let is_reprs = seen.insert(r.md5);
        out.write_all(&r.name)?;
        out.write_all(b"\t")?;
        out.write_all(ib.format(r.length).as_bytes())?;
        out.write_all(b"\t")?;
        out.write_all(&hex_upper(&r.md5))?;
        out.write_all(if rep > 1 { b"\tFALSE\t" } else { b"\tTRUE\t" })?;
        out.write_all(ib.format(rep).as_bytes())?;
        out.write_all(if is_reprs { b"\tFALSE\n" } else { b"\tTRUE\n" })?;
    }
    Ok(total_rep)
}

/// Transcripts loaded for simulation: names in FASTA order, sequences
/// concatenated in one buffer.
pub struct Transcripts {
    pub names: Vec<Vec<u8>>,
    /// Name -> index in `names` (built while loading, for the duplicate check and the
    /// expression-file lookup).
    pub index: FxHashMap<Vec<u8>, usize>,
    pub offsets: Vec<usize>,
    pub lengths: Vec<usize>,
    /// Per transcript, [`FWD_CLEAN`] | [`REV_CLEAN`] bits (see [`classes_all`]); empty until computed.
    pub classes: Vec<u8>,
    /// Shared (without copying) with the background MD5 job; see [`Md5Job`].
    pub seq: Arc<Vec<u8>>,
}

/// The sequence has no `N`: no base of a forward read is skipped by the error model.
pub const FWD_CLEAN: u8 = 1;
/// Every base is one of `ACGTU`: no base of a reverse-complemented read becomes `N`.
pub const REV_CLEAN: u8 = 2;

/// The [`FWD_CLEAN`] / [`REV_CLEAN`] bits of one sequence.
pub fn base_class(s: &[u8]) -> u8 {
    let mut no_n = true;
    let mut acgtu = true;
    for &b in s {
        no_n &= b != b'N';
        acgtu &= matches!(b, b'A' | b'C' | b'G' | b'T' | b'U');
    }
    (if no_n { FWD_CLEAN } else { 0 }) | (if acgtu { REV_CLEAN } else { 0 })
}

impl Transcripts {
    #[inline]
    pub fn seq(&self, i: usize) -> &[u8] {
        &self.seq[self.offsets[i]..self.offsets[i] + self.lengths[i]]
    }

    /// The sequence buffer while the transcripts are being built (it is not shared yet).
    pub fn seq_mut(&mut self) -> &mut Vec<u8> {
        Arc::get_mut(&mut self.seq).expect("sequence buffer is shared while being built")
    }
}

/// Loads the FASTA for simulation. It accepts exactly the inputs that both
/// `scanFasta()` and `init_grc_by_file()` handle with defined behaviour, and
/// fails loudly otherwise.
/// The per-transcript MD5s (used only for the duplicate-sequence warning) are not
/// computed here: see [`md5_all`], which the caller runs in the background.
pub fn load_fasta(path: &Path, simplify: bool) -> Result<Transcripts> {
    let mut rd = AutozipReader::open(path)
        .map_err(|e| crate::cio::open_error(e, "Error: cannot open the fasta file as input".into()))?;
    summary_file_writable()?;
    let mut t = Transcripts {
        names: vec![],
        index: FxHashMap::default(),
        offsets: vec![],
        lengths: vec![],
        classes: vec![],
        seq: Arc::default(),
    };
    // Reserve the sequence buffer once instead of growing (and copying) it by doubling.
    // Only virtual memory is reserved; a failed reservation just falls back to growth.
    if let Ok(m) = std::fs::metadata(path) {
        let est = if rd.is_gzip() {
            m.len().saturating_mul(10)
        } else {
            m.len()
        };
        let _ = t.seq_mut().try_reserve(usize::try_from(est).unwrap_or(usize::MAX / 2));
    }
    let mut open = false;
    let mut line = Vec::with_capacity(LINE_WIDTH);
    let close = |t: &mut Transcripts| -> Result<()> {
        let i = t.names.len() - 1;
        t.lengths[i] = t.seq.len() - t.offsets[i];
        if t.lengths[i] < 1 {
            return Err(crate::cio::raw_message(
                "Error: a transcript has no sequence: '",
                &t.names[i],
                "'",
            ));
        }
        Ok(())
    };
    loop {
        let done = rd.gets_with(LINE_WIDTH - 1, &mut line, |line, r, may_nul| -> Result<bool> {
        if r < 1 {
            return Ok(true);
        }
        if may_nul {
            check_no_nul(line, "the FASTA file")?;
        }
        if r >= LINE_WIDTH - 1 || line[r - 1] != b'\n' {
            if open && t.seq.len() == *t.offsets.last().expect("open") {
                return Err(no_sequence_after_line_width(t.names.last().expect("open")));
            }
            return Err(line_width_error());
        }
        if line[0] == b'>' {
            if open {
                close(&mut t)?;
            }
            let name = header_name(line, simplify).to_vec();
            if name.is_empty() {
                bail!(
                    "Error: Every transcript needs a name. (A header with an empty name makes Rsubread's simReads() behave undefinedly; not supported.)"
                );
            }
            if t.index.contains_key(&name) {
                return Err(crate::cio::raw_message("Error: duplicate sequence name was found : '", &name, "'."));
            }
            t.index.insert(name.clone(), t.names.len());
            t.names.push(name);
            t.offsets.push(t.seq.len());
            t.lengths.push(0);
            open = true;
        } else {
            if !open {
                bail!(
                    "Error: The fasta file did not start correctly! (Data before the first '>' header makes Rsubread's simReads() behave undefinedly; not supported.)"
                );
            }
            let seq = t.seq_mut();
            let at = seq.len();
            seq.extend_from_slice(&line[..r - 1]);
            seq[at..].make_ascii_uppercase();
        }
        Ok(false)
        })?;
        if done {
            break;
        }
    }
    if open {
        close(&mut t)?;
    }
    Ok(t)
}

/// Splits the transcripts into at most `parts` contiguous ranges of about equal total
/// sequence length, so that per-byte work is balanced across threads.
fn ranges_by_bytes(t: &Transcripts, parts: usize) -> Vec<std::ops::Range<usize>> {
    let n = t.names.len();
    let total: usize = t.lengths.iter().sum();
    let parts = parts.clamp(1, n.max(1));
    let per = total.div_ceil(parts).max(1);
    let mut out = Vec::with_capacity(parts);
    let (mut lo, mut acc) = (0, 0);
    for i in 0..n {
        acc += t.lengths[i];
        if acc >= per && out.len() + 1 < parts {
            out.push(lo..i + 1);
            lo = i + 1;
            acc = 0;
        }
    }
    if lo < n || out.is_empty() {
        out.push(lo..n);
    }
    out
}

/// Runs `f(i)` for every transcript on up to `threads` threads (named `name`), in
/// byte-balanced contiguous ranges, and collects the results in transcript order.
fn per_transcript<T: Send + Copy + Default>(
    t: &Transcripts,
    threads: usize,
    name: &str,
    f: impl Fn(&[u8]) -> T + Sync,
) -> Vec<T> {
    let mut out = vec![T::default(); t.names.len()];
    let ranges = ranges_by_bytes(t, threads);
    std::thread::scope(|sc| {
        let mut rest = out.as_mut_slice();
        for r in ranges {
            let (chunk, tail) = rest.split_at_mut(r.len());
            rest = tail;
            let f = &f;
            std::thread::Builder::new()
                .name(name.into())
                .spawn_scoped(sc, move || {
                    for (o, i) in chunk.iter_mut().zip(r) {
                        *o = f(t.seq(i));
                    }
                })
                .expect("spawn worker thread");
        }
    });
    out
}

/// The [`base_class`] of every transcript, on `threads` threads. The read generator uses
/// the classes to skip reading clean sequences.
pub fn classes_all(t: &Transcripts, threads: usize) -> Vec<u8> {
    per_transcript(t, threads, "classes", base_class)
}

/// MD5 of each (uppercased) sequence, as upstream computes it while reading, on
/// `threads` threads. The MD5s are used only for the duplicate-sequence warning.
pub fn md5_all(t: &Transcripts, threads: usize) -> Vec<[u8; 16]> {
    per_transcript(t, threads, "md5", |s| Md5::digest(s).into())
}

/// One worker's `(transcript index, MD5)` pairs.
type Md5Part = Vec<(usize, [u8; 16])>;

/// The MD5s of the expressed transcripts, computed in the background from the moment the
/// FASTA is loaded. Which transcripts are expressed is known only after the fragments are
/// drawn: from then on ([`Md5Job::set_expressed`]) unexpressed transcripts are skipped.
/// The result is used only for the duplicate-sequence warning, which counts expressed
/// transcripts only, so skipped entries never matter.
pub struct Md5Job {
    workers: Vec<std::thread::JoinHandle<Md5Part>>,
    expressed: Arc<OnceLock<Vec<bool>>>,
}

impl Md5Job {
    pub fn start(t: &Transcripts, threads: usize) -> Md5Job {
        let expressed: Arc<OnceLock<Vec<bool>>> = Arc::default();
        let offsets = Arc::new(t.offsets.clone());
        let lengths = Arc::new(t.lengths.clone());
        let workers = ranges_by_bytes(t, threads)
            .into_iter()
            .map(|r| {
                let (seq, offsets, lengths, expressed) = (
                    Arc::clone(&t.seq),
                    Arc::clone(&offsets),
                    Arc::clone(&lengths),
                    Arc::clone(&expressed),
                );
                std::thread::Builder::new()
                    .name("md5".into())
                    .spawn(move || {
                        let mut out = Vec::with_capacity(r.len());
                        for i in r {
                            if expressed.get().is_some_and(|e| !e[i]) {
                                continue;
                            }
                            let s = &seq[offsets[i]..offsets[i] + lengths[i]];
                            out.push((i, Md5::digest(s).into()));
                        }
                        out
                    })
                    .expect("spawn md5 thread")
            })
            .collect();
        Md5Job { workers, expressed }
    }

    /// From now on, transcripts with `expressed[i] == false` are not hashed.
    pub fn set_expressed(&self, expressed: Vec<bool>) {
        let _ = self.expressed.set(expressed);
    }

    /// Waits for the workers. Every transcript marked expressed has its MD5; others may
    /// have `None`.
    pub fn finish(self) -> anyhow::Result<Vec<Option<[u8; 16]>>> {
        let n = self.workers.len();
        let mut out = Vec::new();
        for (k, w) in self.workers.into_iter().enumerate() {
            let part = w.join().map_err(|_| anyhow::anyhow!("MD5 worker panicked"))?;
            if k == 0 {
                out.reserve(part.len() * n);
            }
            for (i, d) in part {
                if out.len() <= i {
                    out.resize(i + 1, None);
                }
                out[i] = Some(d);
            }
        }
        Ok(out)
    }
}
