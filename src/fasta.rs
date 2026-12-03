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
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

/// `TRANSCRIPT_FASTA_LINE_WIDTH` in Rsubread.
const LINE_WIDTH: usize = 1000;

fn line_width_error() -> anyhow::Error {
    anyhow::anyhow!(
        "Error: The line width of the fasta file excessed {LINE_WIDTH} bytes. \
         (Rsubread requires every FASTA line, including the last, to end with a newline and be at most 997 characters long.)"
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

fn hex_upper(d: &[u8]) -> String {
    let mut s = String::with_capacity(32);
    for b in d {
        s.push_str(&format!("{:02X}", b));
    }
    s
}

#[derive(Debug, Clone)]
pub struct SummaryRow {
    pub name: Vec<u8>,
    pub length: i64,
    pub md5: String,
}

/// Reproduces `grc_summary_fasta()`. Returns the rows in input order.
pub fn scan_fasta(path: &Path, simplify: bool) -> Result<Vec<SummaryRow>> {
    let mut rd =
        AutozipReader::open(path).map_err(|_| anyhow::anyhow!("Error: cannot open the fasta file as input"))?;
    let mut rows: Vec<SummaryRow> = Vec::new();
    let mut names: HashMap<Vec<u8>, ()> = HashMap::new();
    let mut seq_name: Option<Vec<u8>> = None;
    let mut seq_len: i64 = 0;
    let mut ctx = Md5::new();
    let mut line = Vec::with_capacity(LINE_WIDTH);
    loop {
        let r = rd.gets(LINE_WIDTH - 1, &mut line)?;
        if r < 1 {
            break;
        }
        check_no_nul(&line, "the FASTA file")?;
        if r >= LINE_WIDTH - 1 || line[r - 1] != b'\n' {
            return Err(line_width_error());
        }
        if line[0] == b'>' {
            if let Some(name) = seq_name.take() {
                if seq_len < 1 {
                    bail!(
                        "Error: a transcript has no sequence: '{}'",
                        String::from_utf8_lossy(&name)
                    );
                }
                let md5 = hex_upper(&std::mem::take(&mut ctx).finalize());
                rows.push(SummaryRow {
                    name,
                    length: seq_len,
                    md5,
                });
                seq_len = 0;
            }
            let name = header_name(&line, simplify).to_vec();
            if names.contains_key(&name) {
                bail!(
                    "Error: duplicate sequence name was found : '{}'.",
                    String::from_utf8_lossy(&name)
                );
            }
            names.insert(name.clone(), ());
            seq_name = Some(name);
            ctx = Md5::new();
        } else {
            // Sequence line. Note: upstream does this even before the first
            // header; those bytes then count towards the first transcript's
            // length (seq_len is not reset at the first header). Reproduced.
            let body = &mut line[..r - 1];
            body.make_ascii_uppercase();
            ctx.update(&*body);
            seq_len += (r - 1) as i64;
        }
    }
    if let Some(name) = seq_name.take() {
        if seq_len < 1 {
            bail!(
                "Error: a transcript has no sequence: '{}'",
                String::from_utf8_lossy(&name)
            );
        }
        let md5 = hex_upper(&ctx.finalize());
        rows.push(SummaryRow {
            name,
            length: seq_len,
            md5,
        });
    }
    Ok(rows)
}

/// Writes the `.faSummary` table byte-for-byte as upstream does, and returns
/// the number of transcripts whose sequence occurs more than once (for the warning).
pub fn write_summary<W: Write>(rows: &[SummaryRow], out: &mut W) -> Result<usize> {
    let mut occ: HashMap<&str, i64> = HashMap::new();
    for r in rows {
        *occ.entry(r.md5.as_str()).or_insert(0) += 1;
    }
    out.write_all(b"TranscriptID\tLength\tMD5\tUnique\tOccurrence\tDuplicated\n")?;
    let mut seen: HashMap<&str, ()> = HashMap::new();
    let mut total_rep = 0usize;
    for r in rows {
        let rep = occ[r.md5.as_str()];
        if rep > 1 {
            total_rep += 1;
        }
        let is_reprs = !seen.contains_key(r.md5.as_str());
        seen.insert(r.md5.as_str(), ());
        out.write_all(&r.name)?;
        writeln!(
            out,
            "\t{}\t{}\t{}\t{}\t{}",
            r.length,
            r.md5,
            if rep > 1 { "FALSE" } else { "TRUE" },
            rep,
            if is_reprs { "FALSE" } else { "TRUE" }
        )?;
    }
    Ok(total_rep)
}

/// Transcripts loaded for simulation: names in FASTA order, sequences
/// concatenated in one buffer.
pub struct Transcripts {
    pub names: Vec<Vec<u8>>,
    pub offsets: Vec<usize>,
    pub lengths: Vec<usize>,
    pub md5: Vec<[u8; 16]>,
    /// Per transcript, [`FWD_CLEAN`] | [`REV_CLEAN`] bits (see [`md5_all`]); empty until computed.
    pub classes: Vec<u8>,
    pub seq: Vec<u8>,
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
}

/// Loads the FASTA for simulation. It accepts exactly the inputs that both
/// `scanFasta()` and `init_grc_by_file()` handle with defined behaviour, and
/// fails loudly otherwise.
/// The per-transcript MD5s (used only for the duplicate-sequence warning) are not
/// computed here: see [`md5_all`], which the caller runs in the background.
pub fn load_fasta(path: &Path, simplify: bool) -> Result<Transcripts> {
    let mut rd =
        AutozipReader::open(path).map_err(|_| anyhow::anyhow!("Error: cannot open the fasta file as input"))?;
    let mut t = Transcripts {
        names: vec![],
        offsets: vec![],
        lengths: vec![],
        md5: vec![],
        classes: vec![],
        seq: vec![],
    };
    // Reserve the sequence buffer once instead of growing (and copying) it by doubling.
    // Only virtual memory is reserved; a failed reservation just falls back to growth.
    if let Ok(m) = std::fs::metadata(path) {
        let est = if rd.is_gzip() {
            m.len().saturating_mul(10)
        } else {
            m.len()
        };
        let _ = t.seq.try_reserve(usize::try_from(est).unwrap_or(usize::MAX / 2));
    }
    let mut names: HashMap<Vec<u8>, ()> = HashMap::new();
    let mut open = false;
    let mut line = Vec::with_capacity(LINE_WIDTH);
    let close = |t: &mut Transcripts| -> Result<()> {
        let i = t.names.len() - 1;
        t.lengths[i] = t.seq.len() - t.offsets[i];
        if t.lengths[i] < 1 {
            bail!(
                "Error: a transcript has no sequence: '{}'",
                String::from_utf8_lossy(&t.names[i])
            );
        }
        Ok(())
    };
    loop {
        let r = rd.gets(LINE_WIDTH - 1, &mut line)?;
        if r < 1 {
            break;
        }
        check_no_nul(&line, "the FASTA file")?;
        if r >= LINE_WIDTH - 1 || line[r - 1] != b'\n' {
            return Err(line_width_error());
        }
        if line[0] == b'>' {
            if open {
                close(&mut t)?;
            }
            let name = header_name(&line, simplify).to_vec();
            if name.is_empty() {
                bail!(
                    "Error: Every transcript needs a name. (A header with an empty name makes Rsubread's simReads() behave undefinedly; not supported.)"
                );
            }
            if names.contains_key(&name) {
                bail!(
                    "Error: duplicate sequence name was found : '{}'.",
                    String::from_utf8_lossy(&name)
                );
            }
            names.insert(name.clone(), ());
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
            let body = &mut line[..r - 1];
            body.make_ascii_uppercase();
            t.seq.extend_from_slice(body);
        }
    }
    if open {
        close(&mut t)?;
    }
    Ok(t)
}

/// MD5 of each (uppercased) sequence, as upstream computes it while reading, and its
/// [`base_class`], on `threads` threads. The MD5s are used only for the duplicate-sequence
/// warning; the classes let the read generator skip reading clean sequences.
pub fn md5_all(t: &Transcripts, threads: usize) -> (Vec<[u8; 16]>, Vec<u8>) {
    let n = t.names.len();
    let mut md5 = vec![[0u8; 16]; n];
    let mut classes = vec![0u8; n];
    let chunk = n.div_ceil(threads.max(1)).max(1);
    std::thread::scope(|sc| {
        for (ci, (out, cls)) in md5.chunks_mut(chunk).zip(classes.chunks_mut(chunk)).enumerate() {
            sc.spawn(move || {
                for (k, (o, c)) in out.iter_mut().zip(cls.iter_mut()).enumerate() {
                    let s = t.seq(ci * chunk + k);
                    *o = Md5::digest(s).into();
                    *c = base_class(s);
                }
            });
        }
    });
    (md5, classes)
}
