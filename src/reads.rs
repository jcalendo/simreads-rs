//! Port of Rsubread's read writer (src/RsimReads.c `simRead_at_main`,
//! `Rgen_one_read_here`, `Rgrc_sequencing_error_read`, `init_grc_by_file`), together with
//! its random generator `myrand_*` (src/core.c:834-873) and `long_random_val`
//! (src/hashtable.c:26-37).

use crate::cio::AutozipReader;
use crate::fasta::Transcripts;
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
        self.seed ^= (self.seed % 858173).wrapping_add(self.seed % 104729);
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

/// Quality reference handling (`init_grc_by_file`, quality part).
pub enum QualitySource<'a> {
    None,
    File(&'a std::path::Path),
    Embedded(&'static [u8]),
}

pub fn load_quality_strings(src: QualitySource, read_length: usize) -> Result<Vec<Vec<u8>>> {
    let mut rd = match src {
        QualitySource::None => return Ok(Vec::new()),
        QualitySource::File(p) => {
            let rd = AutozipReader::open(p)
                .map_err(|_| anyhow::anyhow!("Error: cannot open reference quality file '{}'", p.display()))?;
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
        if !ends_nl {
            // Upstream stores these bytes without a NUL terminator and prints them with
            // "%s": undefined behaviour (heap garbage may follow). Not emulable.
            bail!(
                "the quality reference file has a quality string that is not terminated by a newline \
                 (e.g. a last line without '\\n'). Rsubread's output is undefined for such a file; \
                 please end every line with a newline."
            );
        }
        if rline != read_length + 1 {
            bail!("Error: all your quality strings must be {read_length}-byte long.");
        }
        out.push(line[..read_length].to_vec());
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

/// Generates all reads in Rsubread's order and writes the FASTQ text for R1
/// (and R2) through `sink`. The callback receives the bytes for one fragment
/// (`r1`, `r2`), which lets the caller batch and compress in parallel.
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
pub fn count_replicate_expressed(tx: &Transcripts, n_fragments: &[i32]) -> usize {
    use std::collections::HashSet;
    let mut seen: HashSet<[u8; 16]> = HashSet::new();
    let mut total_dup = 0;
    for (i, md5) in tx.md5.iter().enumerate() {
        let expressed = n_fragments[i] > 0; // seq_exp = 1 + reads > 1
        if expressed && seen.contains(md5) {
            total_dup += 1;
        }
        if expressed {
            seen.insert(*md5);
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
}
