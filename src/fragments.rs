//! Port of Rsubread's `.simFragments()` (R/simReads.R:64-131, Rsubread 2.28.0, Gordon Smyth).
//!
//! Every vectorised R step is reproduced in the same order and with the same
//! floating-point operations, so the R random-number stream is consumed
//! identically:
//!   1. `rmultinom(1, library.size, prob)`
//!   2. `sample.int(frag.len.n, library.size, TRUE, frag.len.p)` for *all* fragments
//!   3. redraws for fragments longer than their transcript, by transcript length
//!   4. `runif(library.size)` for start positions

use crate::rmath::dgamma::dgamma_log;
use crate::rmath::dist::{Sampler, rmultinom, runif01};
use crate::rmath::libm::exp;
use crate::rmath::rng::RRng;
use crate::rmath::vec::{r_cumsum, r_mean, r_sum};
use anyhow::{Result, bail};

pub struct FragParams {
    pub library_size: i32,
    pub min: i32,
    pub max: i32,
    pub mean: f64,
    pub sd: f64,
}

/// The fragment table: one row per fragment, sorted by transcript (as in R's
/// `read.positions` matrix). Transcript ids are 1-based, as in R.
pub struct Fragments {
    pub n_fragments: Vec<i32>,
    pub transcript: Vec<u32>,
    pub frag_len: Vec<u32>,
    /// 1-based start position (R's `StartPosition`).
    pub start: Vec<u32>,
}

/// Fragment-length distribution: `frag.len` and the (unnormalised) `frag.len.p`.
pub fn frag_len_distribution(p: &FragParams) -> Result<(Vec<i32>, Vec<f64>)> {
    // alpha <- (mean/sd)^2 ; R evaluates ^2 as x*x
    let ratio = p.mean / p.sd;
    let alpha = ratio * ratio;
    let beta = p.mean / alpha;
    let frag_len: Vec<i32> = (p.min..=p.max).collect();
    let mut lp = Vec::with_capacity(frag_len.len());
    for &fl in &frag_len {
        lp.push(dgamma_log(fl as f64, alpha, beta)?);
    }
    let m = r_mean(&lp);
    let frag_len_p: Vec<f64> = lp.iter().map(|&v| exp(v - m)).collect();
    Ok((frag_len, frag_len_p))
}

pub fn sim_fragments(
    rng: &mut RRng,
    transcript_lengths: &[i32],
    expression: &[f64],
    p: &FragParams,
) -> Result<Fragments> {
    let (frag_len, frag_len_p) = frag_len_distribution(p)?;
    let frag_len_n = frag_len.len();

    // frag.len.mean <- cumsum(frag.len.p * frag.len) / cumsum(frag.len.p)
    let pf: Vec<f64> = frag_len_p.iter().zip(&frag_len).map(|(&a, &b)| a * b as f64).collect();
    let c1 = r_cumsum(&pf);
    let c2 = r_cumsum(&frag_len_p);
    let frag_len_mean: Vec<f64> = c1.iter().zip(&c2).map(|(a, b)| a / b).collect();

    // effective transcript lengths and expected proportions
    let nt = transcript_lengths.len();
    let mut prob = Vec::with_capacity(nt);
    for t in 0..nt {
        let len = transcript_lengths[t];
        let idx = (len.min(p.max) - p.min + 1).max(1); // 1-based
        let fl = frag_len_mean[(idx - 1) as usize];
        let x = len as f64 - fl + 1.0;
        let eff = if x < 0.0 { 0.0 } else { x }; // pmax(x, 0L)
        prob.push(eff * expression[t]);
    }
    let s = r_sum(&prob);
    for v in prob.iter_mut() {
        *v /= s;
    }

    // 1. number of fragments per transcript
    let n_fragments = rmultinom(rng, p.library_size, &prob)?;

    // rep.int(seq_len(ntranscripts), n.fragments)
    let lib = p.library_size as usize;
    let mut transcript = Vec::with_capacity(lib);
    for (t, &n) in n_fragments.iter().enumerate() {
        transcript.extend(std::iter::repeat_n((t + 1) as u32, n as usize));
    }
    debug_assert_eq!(transcript.len(), lib);
    let tra_len = |row: usize| transcript_lengths[(transcript[row] - 1) as usize];

    // 2. fragment lengths for all fragments
    let sampler = Sampler::new(&frag_len_p)?;
    let mut frag: Vec<u32> = Vec::with_capacity(lib);
    for _ in 0..lib {
        frag.push(frag_len[(sampler.draw(rng) - 1) as usize] as u32);
    }

    // 3. rerun for fragments longer than their transcript
    let short: Vec<usize> = (0..lib).filter(|&r| frag[r] as i64 > tra_len(r) as i64).collect();
    if !short.is_empty() {
        let tra_len_short: Vec<i32> = short.iter().map(|&r| tra_len(r)).collect();
        let mut frag_len_short: Vec<i32> = tra_len_short.clone();
        let which_frag_max = tra_len_short.iter().copied().max().unwrap() - p.min + 1;
        if which_frag_max < 0 {
            bail!(
                "R's seq_len() would fail here (a transcript shorter than fragment.length.min received fragments); \
                 Rsubread::simReads() errors for this input"
            );
        }
        // for (j in seq_len(WhichFragMax)) { k <- which(TraLenShort == frag.len[j]); ... }
        // Bucket the short fragments by transcript length (each bucket in ascending
        // row order, as which() returns them), then visit lengths in j order.
        let mut buckets: std::collections::HashMap<i32, Vec<usize>> = std::collections::HashMap::new();
        for (i, &l) in tra_len_short.iter().enumerate() {
            buckets.entry(l).or_default().push(i);
        }
        for j in 1..=which_frag_max as usize {
            if j > frag_len_n {
                break; // frag.len[j] is NA: which() matches nothing
            }
            let target = frag_len[j - 1];
            if let Some(k) = buckets.get(&target) {
                let sub = Sampler::new(&frag_len_p[..j])?;
                for &i in k {
                    frag_len_short[i] = sub.draw(rng);
                }
            }
        }
        // out[i,"FragmentLength"] <- frag.len[FragLenShort]
        for (pos, &r) in short.iter().enumerate() {
            let idx = frag_len_short[pos];
            if idx < 1 || idx as usize > frag_len_n {
                // frag.len[FragLenShort] is NA (a short transcript whose length is not one
                // of the resampled fragment lengths), so StartPosition is NA too, and .C()
                // refuses it before any C code runs.
                bail!(
                    "NAs in foreign function call (arg 6): R's .simFragments() gives NA fragment lengths and start \
                     positions here (a transcript shorter than fragment.length.min received fragments)"
                );
            }
            frag[r] = frag_len[(idx - 1) as usize] as u32;
        }
    }

    // 4. start positions
    let mut start = Vec::with_capacity(lib);
    for r in 0..lib {
        let u = runif01(rng);
        let span = tra_len(r) - frag[r] as i32;
        if span < 0 {
            bail!(
                "a fragment is longer than its transcript (Rsubread would read outside the sequence; undefined behaviour). \
                 This happens only when a transcript shorter than fragment.length.min gets fragments."
            );
        }
        let x = u * span as f64 + 0.5;
        start.push(1 + x as i32 as u32);
    }
    Ok(Fragments {
        n_fragments,
        transcript,
        frag_len: frag,
        start,
    })
}
