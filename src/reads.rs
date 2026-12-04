//! Port of Rsubread's read writer (src/RsimReads.c `simRead_at_main`,
//! `Rgen_one_read_here`, `Rgrc_sequencing_error_read`, `init_grc_by_file`), together with
//! its random generator `myrand_*` (src/core.c:834-873) and `long_random_val`
//! (src/hashtable.c:26-37).

use crate::cio::AutozipReader;
use crate::fasta::{FWD_CLEAN, REV_CLEAN, Transcripts};
use crate::fragments::Fragments;
use crate::rmath::libm::pow;
use crate::rmath::rng::RRng;
use anyhow::{Result, bail};

/// `MAX_SIMULATION_READ_LEN` in Rsubread.
pub const MAX_SIMULATION_READ_LEN: usize = 250;
const RAND_MAX: i64 = 2147483647; // glibc
const THE_966666773323RD_PRIME: u64 = 28962406029617;
const A_LARGE_PRIME_FOR_MOD: u64 = 24537224085139;

/// Rsubread's `myrand_rand()` generator.
#[cfg_attr(test, derive(Clone))]
pub struct MyRand {
    seed: u64,
    seed2: u64,
}

impl MyRand {
    /// `myrand_srand(0)` inside R: seed from 4 draws of R's `unif_rand()`, then 9 warm-up calls.
    pub fn srand_from_r(rng: &mut RRng) -> MyRand {
        let mut seed: u64 = 0;
        for _ in 0..4 {
            seed = (seed << 16).wrapping_add(((rng.unif_rand() * 65521.0) as i32) as u64);
        }
        let mut m = MyRand { seed, seed2: 0 };
        for _ in 0..9 {
            m.rand();
        }
        m
    }

    #[inline(always)]
    pub fn rand(&mut self) -> i32 {
        // `seed % 104729` by direct remainder computation: see [`rem_104729`].
        self.seed ^= (self.seed % 858173).wrapping_add(rem_104729(self.seed));
        self.seed2 = self.seed2.wrapping_add(self.seed);
        self.seed ^= self.seed2 << 13;
        (((self.seed ^ self.seed2) % THE_966666773323RD_PRIME) % (1 + RAND_MAX as u64)) as i32
    }

    /// `long_random_val()`
    #[inline]
    pub fn long_random_val(&mut self) -> i64 {
        let mut ret: i64 = 0;
        for i in 0..8 {
            if i > 0 {
                ret = (ret << 8) ^ (self.rand() & 0xff) as i64;
            } else {
                ret = (ret << 8) ^ (self.rand() & 0x7f) as i64;
            }
        }
        ret
    }
}

/// `a % 104729`, exactly, for every `u64` (Lemire, Kaser & Kurz, "Faster remainder by
/// direct computation", Software: Practice and Experience 49(6), 2019, Theorem 1: with
/// `M = ceil(2^128 / d)` the result is exact for all `a < 2^N` when `128 >= N + log2(d)`;
/// here `N = 64` and `d < 2^17`). It is on `myrand`'s serial dependency chain. The compiler's
/// division by this constant needs a 65-bit magic number and an add-and-shift fix-up,
/// which this form avoids, so the chain is shorter. (`% 858173` has no fix-up and stays.)
#[inline(always)]
fn rem_104729(a: u64) -> u64 {
    const D: u64 = 104729;
    const M: u128 = u128::MAX / D as u128 + 1;
    let low = M.wrapping_mul(a as u128);
    let lo = ((low as u64) as u128 * D as u128) >> 64;
    let hi = (low >> 64) * D as u128;
    ((hi + lo) >> 64) as u64
}

/// Quality reference handling (`init_grc_by_file`, quality part).
pub enum QualitySource {
    None,
    /// The normalized path (`.check_and_NormPath()`), as the C code gets it.
    File(std::path::PathBuf),
    Embedded(&'static [u8]),
}

pub fn load_quality_strings(src: QualitySource, read_length: usize) -> Result<Vec<Vec<u8>>> {
    let mut rd = match src {
        QualitySource::None => return Ok(Vec::new()),
        // A directory opens with fopen(); fgetc() and fgets() then read nothing, so
        // Rsubread loads no strings (all qualities 'H', no sequencing errors).
        QualitySource::File(p) if p.is_dir() => return Ok(Vec::new()),
        QualitySource::File(p) => {
            let rd = AutozipReader::open(&p).map_err(|e| {
                anyhow::anyhow!(
                    "{}Error: cannot open reference quality file '{}'",
                    crate::cio::inflate_lines(&e),
                    p.display()
                )
            })?;
            if rd.is_gzip() {
                // Upstream: `ret = autozip_open(...); if(ret) error` -- autozip_open returns 1 for
                // gzip input, so Rsubread rejects gzipped quality files and silently writes no reads.
                bail!(
                    "Error: cannot open reference quality file '{}' (Rsubread cannot use a gzipped quality reference: \
                     simReads() then writes no reads at all). Please decompress it.",
                    p.display()
                );
            }
            rd
        }
        QualitySource::Embedded(b) => AutozipReader::from_static(b),
    };
    let mut out = Vec::new();
    let mut line = Vec::new();
    let mut unterminated = false;
    loop {
        let rline = rd.gets(MAX_SIMULATION_READ_LEN, &mut line)?;
        if rline < 1 {
            break;
        }
        crate::cio::check_no_nul(&line, "the quality reference file")?;
        let ends_nl = line[rline - 1] == b'\n';
        if rline == read_length + 1 || (rline == read_length && !ends_nl) {
            // accepted by upstream
        } else {
            bail!("Error: all your quality strings must be {read_length}-byte long.");
        }
        // Upstream stores a string without '\n' with no NUL terminator and prints it with
        // "%s": undefined behaviour (heap garbage may follow), so it is refused below. But
        // Rsubread reads the whole file first: a later chunk of the wrong length stops it
        // with the message above (for example 249-byte lines with read.length = 249, which
        // fgets returns as 249 bytes, then "\n").
        unterminated |= !ends_nl;
        out.push(line[..read_length].to_vec());
    }
    if unterminated {
        bail!(
            "the quality reference file has a quality string that is not terminated by a newline \
             (e.g. a last line without '\\n'). Rsubread's output is undefined for such a file; \
             please end every line with a newline."
        );
    }
    Ok(out)
}

/// `__converting_char_table` (input-files.c:1111): A<->T, C<->G, U->A, everything else N.
#[inline]
fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'U' => b'A',
        _ => b'N',
    }
}

/// `reverse_read(InBuff, read_len, GENE_SPACE_BASE)`
#[inline]
fn reverse_complement(s: &mut [u8]) {
    let n = s.len();
    let mut i = 0;
    while i < n / 2 {
        let r = n - 1 - i;
        let tmp = s[r];
        s[r] = complement(s[i]);
        s[i] = complement(tmp);
        i += 1;
    }
    if i * 2 + 1 == n {
        s[i] = complement(s[i]);
    }
}

/// Precomputed form of upstream's per-base test
/// `float randv = r*1./RAND_MAX; float errorp = pow(10, 3.3 - q*.1); randv < errorp*1.3333333333`.
/// For each quality byte, the set of `r` that triggers a substitution is a prefix
/// `r < cutoff[q]`, because `r -> (float)(r/RAND_MAX)` is non-decreasing. The
/// cutoff is found by binary search on the exact predicate, so the result is identical.
pub struct ErrorModel {
    cutoff: [i64; 256],
}

impl ErrorModel {
    #[inline]
    fn predicate(r: i64, q: u8) -> bool {
        let qub = q as i8 as i32; // `int qub = qua[b];` with signed char
        let randv = ((r as f64) * 1. / RAND_MAX as f64) as f32;
        let errorp = pow(10.0, 3.3 - qub as f64 * 0.1) as f32;
        (randv as f64) < (errorp as f64) * 1.3333333333
    }
    pub fn new() -> Self {
        let mut cutoff = [0i64; 256];
        for q in 0..=255u8 {
            // smallest r in [0, RAND_MAX+1] with predicate false (monotone: true...true false...false)
            let (mut lo, mut hi) = (0i64, RAND_MAX + 1);
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                if Self::predicate(mid, q) {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            cutoff[q as usize] = lo;
        }
        ErrorModel { cutoff }
    }
    #[inline(always)]
    pub fn is_error(&self, r: i32, q: u8) -> bool {
        (r as i64) < self.cutoff[q as usize]
    }
}

impl Default for ErrorModel {
    fn default() -> Self {
        Self::new()
    }
}

pub struct ReadParams {
    pub read_length: usize,
    pub paired_end: bool,
    pub strand_specific: i32,
    pub truth_in_read_names: bool,
}

/// One batch of consecutive fragments in output order: everything the serial generator
/// decided about them (which fragment, which strand, which quality string, which bases
/// are substituted), without the FASTQ text, which [`format_batch`] writes.
#[derive(Default)]
pub struct Batch {
    /// `read_i` (the number in the read name) of the first fragment.
    first: u64,
    /// Per fragment: 0-based transcript, and the 0-based offsets of the 5' and 3' read
    /// windows in it (`pos_small`, `pos_large`).
    t: Vec<u32>,
    pos_small: Vec<u32>,
    pos_large: Vec<u32>,
    r1_at_3end: Vec<bool>,
    /// Per read (R1, then R2 of the same fragment), only with quality strings: the
    /// quality string's index and the number of substituted bases.
    qidx: Vec<u32>,
    nsub: Vec<u16>,
    /// The substitutions, read after read: `(position << 2) | index into "ACGT"`.
    subs: Vec<u16>,
}

impl Batch {
    fn new(first: u64, cap: usize) -> Batch {
        Batch {
            first,
            t: Vec::with_capacity(cap),
            pos_small: Vec::with_capacity(cap),
            pos_large: Vec::with_capacity(cap),
            r1_at_3end: Vec::with_capacity(cap),
            ..Batch::default()
        }
    }
    fn len(&self) -> usize {
        self.t.len()
    }
}

/// Runs Rsubread's read loop (`simRead_at_main`, `Rgen_one_read_here`,
/// `Rgrc_sequencing_error_read`) with exactly upstream's sequence of `myrand` calls, and
/// hands the decisions to `emit` in batches of `batch_frags` fragments, in output order.
///
/// Upstream copies each read window, reverse-complements it for the minus strand, and
/// then, base by base, skips `N`s and otherwise draws `myrand` to decide on a
/// substitution. Only the skip test reads the sequence: a forward base is skipped if it
/// is `N`, a reverse-complemented one if the original base is not one of `ACGTU`
/// (`__converting_char_table` turns every other byte into `N`), and a substitution never
/// changes a later base's test. For transcripts whose [`crate::fasta::base_class`] rules
/// out skips, the sequence is not read at all here.
pub fn produce_batches(
    mr: &mut MyRand,
    tx: &Transcripts,
    frags: &Fragments,
    quals: &[Vec<u8>],
    p: &ReadParams,
    batch_frags: usize,
    emit: &mut dyn FnMut(Batch) -> Result<()>,
) -> Result<()> {
    let total_reads = frags.transcript.len() as u64;
    let rl = p.read_length;
    let em = ErrorModel::new();
    let batch_frags = batch_frags.max(1);

    // read_pick_i from 4 x 16 bits
    let mut read_pick_i: u64 = (mr.rand() & 0xffff) as u64;
    for _ in 0..3 {
        read_pick_i = 0x10000u64
            .wrapping_mul(read_pick_i)
            .wrapping_add((mr.rand() & 0xffff) as u64);
    }

    // Upstream: `read_pick_i %= total; ...; read_pick_i += A_LARGE_PRIME_FOR_MOD;`.
    // After the first reduction read_pick_i < total, so (read_pick_i + PRIME) % total equals
    // read_pick_i + (PRIME % total), minus total if that reaches total: no division per read.
    // The pick order depends on nothing drawn per read, so the fragment entries of upcoming
    // reads can be prefetched (a cache hint only; values are unchanged).
    if total_reads == 0 {
        return Ok(());
    }
    read_pick_i %= total_reads;
    let step = A_LARGE_PRIME_FOR_MOD % total_reads;
    let advance = |p: u64| {
        let q = p + step;
        if q >= total_reads { q - total_reads } else { q }
    };
    let ahead = |mut p: u64, n: usize| {
        for _ in 0..n {
            p = advance(p);
        }
        p
    };
    let mut pf_frag = ahead(read_pick_i, PF_FRAG);
    let mut pf_tx = ahead(read_pick_i, PF_TX);

    let mut b = Batch::new(0, batch_frags);
    for read_i in 0..total_reads {
        {
            let k = pf_frag as usize;
            prefetch(frags.transcript.as_ptr().wrapping_add(k));
            prefetch(frags.start.as_ptr().wrapping_add(k));
            prefetch(frags.frag_len.as_ptr().wrapping_add(k));
            let t = frags.transcript[pf_tx as usize] as usize - 1;
            prefetch(tx.lengths.as_ptr().wrapping_add(t));
            prefetch(tx.offsets.as_ptr().wrapping_add(t));
            prefetch(tx.classes.as_ptr().wrapping_add(t));
            pf_frag = advance(pf_frag);
            pf_tx = advance(pf_tx);
        }
        let pick = read_pick_i as usize;
        let t = frags.transcript[pick] as usize - 1;
        let start_offset = frags.start[pick] as i64 - 1;
        let end_offset = start_offset + frags.frag_len[pick] as i64;
        let is_r1_at_3end = match p.strand_specific {
            1 => false,
            2 => true,
            _ => mr.rand() % 2 != 0,
        };
        let pos_small = start_offset;
        let pos_large = end_offset - rl as i64;
        let (my1, mate1) = if is_r1_at_3end {
            (pos_large, pos_small)
        } else {
            (pos_small, pos_large)
        };
        let len = tx.lengths[t];
        let windows = [my1, mate1];
        for pos in &windows[..if p.paired_end { 2 } else { 1 }] {
            if *pos < 0 || *pos as usize + rl > len {
                bail!(
                    "internal: read outside transcript '{}' ({} bases; wanted {})",
                    String::from_utf8_lossy(&tx.names[t]),
                    len,
                    pos + rl as i64
                );
            }
        }
        if !quals.is_empty() {
            let cls = tx.classes.get(t).copied().unwrap_or(0);
            let seq = tx.seq(t);
            draw_errors(mr, &em, quals, rl, seq, my1 as usize, is_r1_at_3end, cls, &mut b);
            if p.paired_end {
                draw_errors(mr, &em, quals, rl, seq, mate1 as usize, !is_r1_at_3end, cls, &mut b);
            }
        }
        b.t.push(t as u32);
        b.pos_small.push(pos_small as u32);
        b.pos_large.push(pos_large as u32);
        b.r1_at_3end.push(is_r1_at_3end);
        if b.len() == batch_frags {
            emit(std::mem::replace(&mut b, Batch::new(read_i + 1, batch_frags)))?;
        }
        read_pick_i = advance(read_pick_i);
    }
    if b.len() > 0 {
        emit(b)?;
    }
    Ok(())
}

/// The `myrand` draws of one read with quality strings (`long_random_val` for the quality
/// string, then `Rgrc_sequencing_error_read`), recorded in `b`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn draw_errors(
    mr: &mut MyRand,
    em: &ErrorModel,
    quals: &[Vec<u8>],
    rl: usize,
    seq: &[u8],
    s: usize,
    negative: bool,
    cls: u8,
    b: &mut Batch,
) {
    let ii = (mr.long_random_val() % quals.len() as i64) as usize;
    let q = &quals[ii][..rl];
    let n0 = b.subs.len();
    if cls & (if negative { REV_CLEAN } else { FWD_CLEAN }) != 0 {
        for (i, &qb) in q.iter().enumerate() {
            let r = mr.rand();
            if em.is_error(r, qb) {
                b.subs.push(((i as u16) << 2) | (mr.rand() % 4) as u16);
            }
        }
    } else {
        let w = &seq[s..s + rl];
        for (i, &qb) in q.iter().enumerate() {
            let skip = if negative {
                !matches!(w[rl - 1 - i], b'A' | b'C' | b'G' | b'T' | b'U')
            } else {
                w[i] == b'N'
            };
            if skip {
                continue;
            }
            let r = mr.rand();
            if em.is_error(r, qb) {
                b.subs.push(((i as u16) << 2) | (mr.rand() % 4) as u16);
            }
        }
    }
    b.qidx.push(ii as u32);
    b.nsub.push((b.subs.len() - n0) as u16);
}

/// Writes the FASTQ text of a batch from [`produce_batches`]: R1 records to `out1`, R2
/// records to `out2`, byte for byte as upstream's `Rgen_one_read_here` prints them.
pub fn format_batch(
    b: &Batch,
    tx: &Transcripts,
    quals: &[Vec<u8>],
    p: &ReadParams,
    out1: &mut Vec<u8>,
    out2: &mut Vec<u8>,
) {
    let n = b.len();
    let mut cur = Cursor { ri: 0, si: 0 };
    let mut numbuf = itoa_buf();
    for k in 0..n {
        // The windows of upcoming reads are known: prefetch them (a cache hint only).
        if k + PF_TX < n {
            prefetch(tx.offsets.as_ptr().wrapping_add(b.t[k + PF_TX] as usize));
        }
        if k + PF_SEQ < n {
            let j = k + PF_SEQ;
            let base = tx.offsets[b.t[j] as usize];
            for pos in [base + b.pos_small[j] as usize, base + b.pos_large[j] as usize] {
                let mut off = 0;
                while off < p.read_length + 63 {
                    prefetch(tx.seq.as_ptr().wrapping_add(pos + off));
                    off += 64;
                }
            }
        }
        let t = b.t[k] as usize;
        let r13 = b.r1_at_3end[k];
        let (small, large) = (b.pos_small[k] as i64, b.pos_large[k] as i64);
        let (my1, mate1) = if r13 { (large, small) } else { (small, large) };
        let rno = b.first + k as u64;
        let pe = if p.paired_end { 0 } else { -1 };
        write_read(
            b,
            tx,
            quals,
            p,
            t,
            my1,
            pe,
            r13,
            rno,
            mate1,
            &mut cur,
            &mut numbuf,
            out1,
        );
        if p.paired_end {
            write_read(
                b,
                tx,
                quals,
                p,
                t,
                mate1,
                1,
                !r13,
                rno,
                my1,
                &mut cur,
                &mut numbuf,
                out2,
            );
        }
    }
}

/// Position in a batch's per-read records while formatting it.
struct Cursor {
    ri: usize,
    si: usize,
}

/// Quality string printed when no quality reference is used (`fake_qual`).
const FAKE_QUAL: [u8; MAX_SIMULATION_READ_LEN] = [b'H'; MAX_SIMULATION_READ_LEN];

/// One FASTQ record, as in `Rgen_one_read_here`.
#[allow(clippy::too_many_arguments)]
#[inline]
fn write_read(
    b: &Batch,
    tx: &Transcripts,
    quals: &[Vec<u8>],
    p: &ReadParams,
    t: usize,
    seq_start_pos: i64,
    is_pe_second: i32,
    trans_negative: bool,
    rno: u64,
    mate_pos: i64,
    cur: &mut Cursor,
    numbuf: &mut [u8; 24],
    out: &mut Vec<u8>,
) {
    let rl = p.read_length;
    // "@R%09llu..."
    out.push(b'@');
    out.push(b'R');
    push_u64_09(out, rno, numbuf);
    if p.truth_in_read_names {
        out.push(b':');
        out.extend_from_slice(&tx.names[t]);
        out.push(b':');
        if is_pe_second < 0 {
            push_i64(out, 1 + seq_start_pos, numbuf);
        } else {
            let (r1_pos, r2_pos) = if is_pe_second != 0 {
                (mate_pos, seq_start_pos)
            } else {
                (seq_start_pos, mate_pos)
            };
            push_i64(out, 1 + r1_pos, numbuf);
            out.push(b':');
            push_i64(out, 1 + r2_pos, numbuf);
        }
    }
    out.push(b'\n');
    let s = seq_start_pos as usize;
    let at = out.len();
    out.extend_from_slice(&tx.seq(t)[s..s + rl]);
    let read = &mut out[at..];
    if trans_negative {
        reverse_complement(read);
    }
    let qual: &[u8] = if !quals.is_empty() {
        let n = b.nsub[cur.ri] as usize;
        for &sub in &b.subs[cur.si..cur.si + n] {
            read[(sub >> 2) as usize] = b"ACGT"[(sub & 3) as usize];
        }
        cur.si += n;
        let q = &quals[b.qidx[cur.ri] as usize];
        cur.ri += 1;
        q
    } else {
        &FAKE_QUAL[..rl]
    };
    out.extend_from_slice(b"\n+\n");
    out.extend_from_slice(qual);
    out.push(b'\n');
}

/// Prefetch distances, in reads, for the three dependent loads of a read: the fragment
/// entry, then the transcript's offset, then the sequence window.
const PF_FRAG: usize = 24;
const PF_TX: usize = 12;
const PF_SEQ: usize = 6;

/// A cache hint. Never faults and has no effect on values, even for an out-of-range address.
#[inline(always)]
fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    unsafe {
        std::arch::x86_64::_mm_prefetch::<{ std::arch::x86_64::_MM_HINT_T0 }>(p as *const i8);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
#[inline]
fn one_read(
    mr: &mut MyRand,
    tx: &Transcripts,
    names: &[Vec<u8>],
    seq_no: usize,
    seq_start_pos: i64,
    is_pe_second: i32,
    trans_negative: bool,
    rno: u64,
    mate_pos: i64,
    quals: &[Vec<u8>],
    em: &ErrorModel,
    fake_qual: &[u8],
    p: &ReadParams,
    seqbuf: &mut [u8],
    numbuf: &mut [u8; 24],
    out: &mut Vec<u8>,
) -> Result<()> {
    let rl = p.read_length;
    let t = seq_no - 1;
    let seq = tx.seq(t);
    if seq_start_pos < 0 || seq_start_pos as usize + rl > seq.len() {
        bail!(
            "internal: read outside transcript '{}' ({} bases; wanted {})",
            String::from_utf8_lossy(&names[t]),
            seq.len(),
            seq_start_pos + rl as i64
        );
    }
    let s = seq_start_pos as usize;
    seqbuf.copy_from_slice(&seq[s..s + rl]);
    if trans_negative {
        reverse_complement(seqbuf);
    }
    let qual: &[u8] = if !quals.is_empty() {
        let ii = (mr.long_random_val() % quals.len() as i64) as usize;
        let q = &quals[ii];
        for b in 0..rl {
            if seqbuf[b] == b'N' {
                continue;
            }
            let r = mr.rand();
            if em.is_error(r, q[b]) {
                seqbuf[b] = b"ACGT"[(mr.rand() % 4) as usize];
            }
        }
        q
    } else {
        fake_qual
    };
    // "@R%09llu..."
    out.push(b'@');
    out.push(b'R');
    push_u64_09(out, rno, numbuf);
    if p.truth_in_read_names {
        out.push(b':');
        out.extend_from_slice(&names[t]);
        out.push(b':');
        if is_pe_second < 0 {
            push_i64(out, 1 + seq_start_pos, numbuf);
        } else {
            let (r1_pos, r2_pos) = if is_pe_second != 0 {
                (mate_pos, seq_start_pos)
            } else {
                (seq_start_pos, mate_pos)
            };
            push_i64(out, 1 + r1_pos, numbuf);
            out.push(b':');
            push_i64(out, 1 + r2_pos, numbuf);
        }
    }
    out.push(b'\n');
    out.extend_from_slice(seqbuf);
    out.extend_from_slice(b"\n+\n");
    out.extend_from_slice(qual);
    out.push(b'\n');
    Ok(())
}

/// The single-threaded generator that [`produce_batches`] + [`format_batch`] replaced, kept
/// as the reference they are tested against.
/// Generates all reads in Rsubread's order and writes the FASTQ text for R1
/// (and R2) through `sink`. The callback receives the bytes for one fragment
/// (`r1`, `r2`), which lets the caller batch and compress in parallel.
#[cfg(test)]
pub fn generate_reads<F: FnMut(&[u8], &[u8]) -> Result<()>>(
    mr: &mut MyRand,
    tx: &Transcripts,
    names_from_r: &[Vec<u8>],
    frags: &Fragments,
    quals: &[Vec<u8>],
    p: &ReadParams,
    mut sink: F,
) -> Result<()> {
    let total_reads = frags.transcript.len() as u64;
    let rl = p.read_length;
    let em = ErrorModel::new();
    let fake_qual = vec![b'H'; rl];

    // read_pick_i from 4 x 16 bits
    let mut read_pick_i: u64 = (mr.rand() & 0xffff) as u64;
    for _ in 0..3 {
        read_pick_i = 0x10000u64
            .wrapping_mul(read_pick_i)
            .wrapping_add((mr.rand() & 0xffff) as u64);
    }

    let mut r1 = Vec::with_capacity(512);
    let mut r2 = Vec::with_capacity(512);
    let mut seqbuf = vec![0u8; rl];
    let mut numbuf = itoa_buf();

    // Upstream: `read_pick_i %= total; ...; read_pick_i += A_LARGE_PRIME_FOR_MOD;`.
    // After the first reduction read_pick_i < total, so (read_pick_i + PRIME) % total equals
    // read_pick_i + (PRIME % total), minus total if that reaches total: no division per read.
    // The pick order depends on nothing drawn per read, so the fragment entries and sequence
    // windows of upcoming reads can be prefetched (a cache hint only; values are unchanged).
    if total_reads == 0 {
        return Ok(());
    }
    read_pick_i %= total_reads;
    let step = A_LARGE_PRIME_FOR_MOD % total_reads;
    let advance = |p: u64| {
        let q = p + step;
        if q >= total_reads { q - total_reads } else { q }
    };
    let ahead = |mut p: u64, n: usize| {
        for _ in 0..n {
            p = advance(p);
        }
        p
    };
    let mut pf_frag = ahead(read_pick_i, PF_FRAG);
    let mut pf_tx = ahead(read_pick_i, PF_TX);
    let mut pf_seq = ahead(read_pick_i, PF_SEQ);

    for read_i in 0..total_reads {
        {
            let k = pf_frag as usize;
            prefetch(frags.transcript.as_ptr().wrapping_add(k));
            prefetch(frags.start.as_ptr().wrapping_add(k));
            prefetch(frags.frag_len.as_ptr().wrapping_add(k));
            let k = pf_tx as usize;
            let t = frags.transcript[k] as usize - 1;
            prefetch(tx.offsets.as_ptr().wrapping_add(t));
            prefetch(tx.lengths.as_ptr().wrapping_add(t));
            let k = pf_seq as usize;
            let t = frags.transcript[k] as usize - 1;
            let base = tx.offsets[t] + frags.start[k] as usize - 1;
            let far = base + frags.frag_len[k] as usize - rl;
            for pos in [base, far] {
                let mut off = 0;
                while off < rl + 63 {
                    prefetch(tx.seq.as_ptr().wrapping_add(pos + off));
                    off += 64;
                }
            }
            pf_frag = advance(pf_frag);
            pf_tx = advance(pf_tx);
            pf_seq = advance(pf_seq);
        }
        let pick = read_pick_i as usize;
        let tid = frags.transcript[pick] as usize; // 1-based
        let start_offset = frags.start[pick] as i64 - 1;
        let end_offset = start_offset + frags.frag_len[pick] as i64;
        let is_r1_at_3end = match p.strand_specific {
            1 => false,
            2 => true,
            _ => mr.rand() % 2 != 0,
        };
        let pos_small = start_offset;
        let pos_large = end_offset - rl as i64;
        r1.clear();
        r2.clear();
        let (my1, mate1) = if is_r1_at_3end {
            (pos_large, pos_small)
        } else {
            (pos_small, pos_large)
        };
        one_read(
            mr,
            tx,
            names_from_r,
            tid,
            my1,
            if p.paired_end { 0 } else { -1 },
            is_r1_at_3end,
            read_i,
            mate1,
            quals,
            &em,
            &fake_qual,
            p,
            &mut seqbuf,
            &mut numbuf,
            &mut r1,
        )?;
        if p.paired_end {
            one_read(
                mr,
                tx,
                names_from_r,
                tid,
                mate1,
                1,
                !is_r1_at_3end,
                read_i,
                my1,
                quals,
                &em,
                &fake_qual,
                p,
                &mut seqbuf,
                &mut numbuf,
                &mut r2,
            )?;
        }
        sink(&r1, &r2)?;
        read_pick_i = advance(read_pick_i);
    }
    Ok(())
}

fn itoa_buf() -> [u8; 24] {
    [0u8; 24]
}

/// printf("%09llu")
#[inline]
fn push_u64_09(out: &mut Vec<u8>, mut v: u64, buf: &mut [u8; 24]) {
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    let digits = buf.len() - i;
    for _ in digits..9 {
        out.push(b'0');
    }
    out.extend_from_slice(&buf[i..]);
}

/// printf("%d")
#[inline]
fn push_i64(out: &mut Vec<u8>, v: i64, buf: &mut [u8; 24]) {
    if v < 0 {
        out.push(b'-');
    }
    let mut u = v.unsigned_abs();
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (u % 10) as u8;
        u /= 10;
        if u == 0 {
            break;
        }
    }
    out.extend_from_slice(&buf[i..]);
}

/// The duplicate-sequence warning printed by `init_grc_by_file` when transcripts
/// with identical sequences both receive reads.
pub fn count_replicate_expressed(md5s: &[Option<[u8; 16]>], n_fragments: &[i32]) -> usize {
    use std::collections::HashSet;
    let mut seen: HashSet<[u8; 16]> = HashSet::new();
    let mut total_dup = 0;
    for (i, &n) in n_fragments.iter().enumerate() {
        if n <= 0 {
            continue; // seq_exp = 1 + reads > 1
        }
        let md5 = md5s.get(i).copied().flatten().expect("MD5 of an expressed transcript");
        if !seen.insert(md5) {
            total_dup += 1;
        }
    }
    total_dup
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp() {
        let mut s = b"ACGTUNX".to_vec();
        reverse_complement(&mut s);
        assert_eq!(&s, b"NNAACGT");
        let mut s = b"AACG".to_vec();
        reverse_complement(&mut s);
        assert_eq!(&s, b"CGTT");
    }

    #[test]
    fn error_cutoff_equals_predicate() {
        let em = ErrorModel::new();
        let mut x: u64 = 12345;
        for q in [b'!', b'#', b'(', b'5', b'?', b'F', b'H', b'J', b'~', 0x80u8, 0xff] {
            let c = em.cutoff[q as usize];
            for r in [0i64, 1, c - 2, c - 1, c, c + 1, RAND_MAX] {
                if !(0..=RAND_MAX).contains(&r) {
                    continue;
                }
                assert_eq!(em.is_error(r as i32, q), ErrorModel::predicate(r, q), "q={q} r={r}");
            }
            for _ in 0..20000 {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                let r = (x % (RAND_MAX as u64 + 1)) as i64;
                assert_eq!(em.is_error(r as i32, q), ErrorModel::predicate(r, q));
            }
        }
    }

    #[test]
    fn fmt09() {
        let mut v = Vec::new();
        let mut b = itoa_buf();
        push_u64_09(&mut v, 0, &mut b);
        push_u64_09(&mut v, 1234567890, &mut b);
        assert_eq!(&v, b"0000000001234567890");
    }

    /// The batch producer + formatter must write exactly what the single-threaded
    /// generator writes: random transcripts with N, U and other bytes on both strands,
    /// every strand mode, SE/PE, truth names, with and without quality strings
    /// (including bytes >= 0x80, which are negative in C), and any batch size.
    #[test]
    fn batches_match_reference_generator() {
        let mut x: u64 = 0x9E3779B97F4A7C15;
        let mut rnd = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        for case in 0..240u64 {
            let rl = [1usize, 2, 7, 50, 75, 100, 248][(case % 7) as usize];
            let alphabet: &[u8] = match case % 4 {
                0 => b"ACGT",
                1 => b"ACGTN",
                2 => b"ACGTUNRYKM",
                _ => b"ACGTACGTACGTACGTN",
            };
            let n_tx = 1 + rnd(12) as usize;
            let mut t = Transcripts {
                names: vec![],
                index: Default::default(),
                offsets: vec![],
                lengths: vec![],
                classes: vec![],
                seq: Default::default(),
            };
            for i in 0..n_tx {
                let len = rl + rnd(400) as usize;
                t.names.push(format!("tx{i}").into_bytes());
                t.offsets.push(t.seq.len());
                t.lengths.push(len);
                let seq = t.seq_mut();
                for _ in 0..len {
                    // Some transcripts are fully clean, the others drawn from the alphabet.
                    let a: &[u8] = if i % 3 == 0 { b"ACGT" } else { alphabet };
                    seq.push(a[rnd(a.len() as u64) as usize]);
                }
            }
            t.classes = (0..n_tx).map(|i| crate::fasta::base_class(t.seq(i))).collect();
            let n_frag = 1 + rnd(3000) as usize;
            let mut frags = Fragments {
                n_fragments: vec![0; n_tx],
                transcript: vec![],
                frag_len: vec![],
                start: vec![],
            };
            for _ in 0..n_frag {
                let ti = rnd(n_tx as u64) as usize;
                let len = t.lengths[ti];
                let fl = rl + rnd((len - rl + 1) as u64) as usize;
                let st = 1 + rnd((len - fl + 1) as u64) as usize;
                frags.transcript.push(ti as u32 + 1);
                frags.frag_len.push(fl as u32);
                frags.start.push(st as u32);
                frags.n_fragments[ti] += 1;
            }
            let quals: Vec<Vec<u8>> = if case % 3 == 0 {
                vec![]
            } else {
                (0..1 + rnd(20))
                    .map(|_| {
                        (0..rl)
                            .map(|_| {
                                if case % 5 == 0 {
                                    rnd(256) as u8
                                } else {
                                    33 + rnd(42) as u8
                                }
                            })
                            .collect()
                    })
                    .collect()
            };
            let p = ReadParams {
                read_length: rl,
                paired_end: case % 2 == 1,
                strand_specific: ((case / 2) % 3) as i32,
                truth_in_read_names: case % 4 >= 2,
            };
            let mr0 = MyRand {
                seed: 0x1234_5678_9abc ^ case.wrapping_mul(0x9E37_79B9),
                seed2: case,
            };
            let (mut want1, mut want2) = (Vec::new(), Vec::new());
            let mut mr = mr0.clone();
            generate_reads(&mut mr, &t, &t.names, &frags, &quals, &p, |a, b| {
                want1.extend_from_slice(a);
                want2.extend_from_slice(b);
                Ok(())
            })
            .unwrap();
            let after_ref = mr.rand();
            let batch_frags = 1 + rnd(700) as usize;
            let (mut got1, mut got2) = (Vec::new(), Vec::new());
            let mut mr = mr0.clone();
            let mut emit = |b: Batch| {
                format_batch(&b, &t, &quals, &p, &mut got1, &mut got2);
                Ok(())
            };
            produce_batches(&mut mr, &t, &frags, &quals, &p, batch_frags, &mut emit).unwrap();
            assert!(want1 == got1 && want2 == got2, "case {case}: output differs");
            assert_eq!(after_ref, mr.rand(), "case {case}: myrand sequence differs");
        }
    }

    #[test]
    fn rem_104729_is_exact() {
        let d = 104729u64;
        let mut edges = vec![0u64, 1, 2, u64::MAX, u64::MAX - 1, 1 << 63, (1 << 63) - 1];
        for k in [1u64, 2, 3, 1 << 20, u64::MAX / d - 1, u64::MAX / d] {
            for off in [-1i64, 0, 1] {
                edges.push((k * d).wrapping_add(off as u64));
            }
        }
        for b in 0..64 {
            edges.push(1u64 << b);
            edges.push((1u64 << b).wrapping_sub(1));
        }
        for &a in &edges {
            assert_eq!(rem_104729(a), a % d, "a={a}");
        }
        let mut x: u64 = 0x2545F4914F6CDD1D;
        for _ in 0..20_000_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            assert_eq!(rem_104729(x), x % d);
            let y = x >> (x & 63); // small and medium magnitudes too
            assert_eq!(rem_104729(y), y % d);
        }
    }
}
