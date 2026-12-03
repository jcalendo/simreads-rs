//! Ports of the R 4.6.2 random-variate code reached by `.simFragments()`:
//! `rbinom` (nmath/rbinom.c), `rmultinom` (nmath/rmultinom.c + stats/src/random.c),
//! `sample.int(n, size, replace = TRUE, prob)` (main/random.c, main/sort.c `revsort`),
//! `R_unif_index`/`rbits` (main/RNG.c, sample.kind = "Rejection"), and `runif` (nmath/runif.c).
//! Statement order and floating-point operation order follow the C sources.

use super::ld::LD;
use super::libm::{log, log2, sqrt};
use super::rng::RRng;
use anyhow::{Result, bail};

/// `R_pow_di(x, n)` (main/arithmetic.c).
fn r_pow_di(mut x: f64, mut n: i32) -> f64 {
    let mut xn = 1.0;
    if x.is_nan() {
        return x;
    }
    if n != 0 {
        if !x.is_finite() {
            return super::libm::pow(x, n as f64);
        }
        let is_neg = n < 0;
        if is_neg {
            n = -n;
        }
        loop {
            if n & 1 != 0 {
                xn *= x;
            }
            n >>= 1;
            if n != 0 {
                x *= x;
            } else {
                break;
            }
        }
        if is_neg {
            xn = 1. / xn;
        }
    }
    xn
}

/// `rbinom(nin, pp)`. Only reached with a finite integer `0 <= nin < INT_MAX` and `0 <= pp < 1`.
/// R caches the setup in statics; recomputing it gives identical values.
pub fn rbinom(rng: &mut RRng, nin: f64, pp: f64) -> f64 {
    let r0 = nin.round_ties_even();
    if !nin.is_finite() || r0 != nin || !pp.is_finite() || r0 < 0. || pp < 0. || pp > 1. {
        return f64::NAN;
    }
    if r0 == 0. || pp == 0. {
        return 0.;
    }
    if pp == 1. {
        return r0;
    }
    assert!(r0 < i32::MAX as f64, "rbinom: n >= INT_MAX is not supported");
    let n = r0 as i32;

    let p = pp.min(1. - pp);
    let q = 1. - p;
    let np = n as f64 * p;
    let r = p / q;
    let g = r * (n as f64 + 1.);

    let mut ix: i32;
    if np < 30.0 {
        // inverse cdf logic for mean less than 30
        let qn = r_pow_di(q, n);
        'outer: loop {
            ix = 0;
            let mut f = qn;
            let mut u = rng.unif_rand();
            loop {
                if u < f {
                    break 'outer;
                }
                if ix > 110 {
                    break;
                }
                u -= f;
                ix += 1;
                f *= g / ix as f64 - r;
            }
        }
    } else {
        let ffm = np + p;
        let m = ffm as i32;
        let fm = m as f64;
        let npq = np * q;
        let p1 = ((2.195 * sqrt(npq) - 4.6 * q) as i32) as f64 + 0.5;
        let xm = fm + 0.5;
        let xl = xm - p1;
        let xr = xm + p1;
        let c = 0.134 + 20.5 / (15.3 + fm);
        let mut al = (ffm - xl) / (ffm - xl * p);
        let xll = al * (1.0 + 0.5 * al);
        al = (xr - ffm) / (xr * q);
        let xlr = al * (1.0 + 0.5 * al);
        let p2 = p1 * (1.0 + c + c);
        let p3 = p2 + c / xll;
        let p4 = p3 + c / xlr;
        loop {
            let u = rng.unif_rand() * p4;
            let mut v = rng.unif_rand();
            // triangular region
            if u <= p1 {
                ix = (xm - p1 * v + u) as i32;
                break;
            }
            // parallelogram region
            if u <= p2 {
                let x = xl + (u - p1) / c;
                v = v * c + 1.0 - (xm - x).abs() / p1;
                if v > 1.0 || v <= 0. {
                    continue;
                }
                ix = x as i32;
            } else if u > p3 {
                // right tail
                ix = (xr - log(v) / xlr) as i32;
                if ix > n {
                    continue;
                }
                v = v * (u - p3) * xlr;
            } else {
                // left tail
                ix = (xl + log(v) / xll) as i32;
                if ix < 0 {
                    continue;
                }
                v = v * (u - p2) * xll;
            }
            // determine appropriate way to perform accept/reject test
            let k = (ix - m).abs();
            if k <= 20 || k as f64 >= npq / 2. - 1. {
                // explicit evaluation
                let mut f = 1.0;
                if m < ix {
                    for i in (m + 1)..=ix {
                        f *= g / i as f64 - r;
                    }
                } else if m != ix {
                    for i in (ix + 1)..=m {
                        f /= g / i as f64 - r;
                    }
                }
                if v <= f {
                    break;
                }
            } else {
                // squeezing using upper and lower bounds on log(f(x))
                let kf = k as f64;
                let amaxp = (kf / npq) * ((kf * (kf / 3. + 0.625) + 0.1666666666666) / npq + 0.5);
                let ynorm = -(k * k) as f64 / (2.0 * npq);
                let alv = log(v);
                if alv < ynorm - amaxp {
                    break;
                }
                if alv <= ynorm + amaxp {
                    // stirling's formula to machine accuracy
                    let x1 = (ix + 1) as f64;
                    let f1 = fm + 1.0;
                    let z = (n + 1) as f64 - fm;
                    let w = (n - ix) as f64 + 1.0;
                    let z2 = z * z;
                    let x2 = x1 * x1;
                    let f2 = f1 * f1;
                    let w2 = w * w;
                    let bound = xm * log(f1 / x1)
                        + ((n - m) as f64 + 0.5) * log(z / w)
                        + ((ix - m) as f64) * log(w * p / (x1 * q))
                        + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / f2) / f2) / f2) / f2) / f1 / 166320.0
                        + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / z2) / z2) / z2) / z2) / z / 166320.0
                        + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / x2) / x2) / x2) / x2) / x1 / 166320.0
                        + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / w2) / w2) / w2) / w2) / w / 166320.;
                    if alv <= bound {
                        break;
                    }
                }
            }
        }
    }
    // finis:
    if pp > 0.5 {
        ix = n - ix;
    }
    ix as f64
}

/// `FixupProb` (identical in main/random.c and stats/src/random.c for our use):
/// double-precision sum of positive entries, then divide every entry.
fn fixup_prob(p: &mut [f64]) -> Result<()> {
    let mut sum = 0.0f64;
    let mut npos = 0usize;
    for &x in p.iter() {
        if !x.is_finite() {
            bail!("NA in probability vector");
        }
        if x < 0.0 {
            bail!("negative probability");
        }
        if x > 0.0 {
            npos += 1;
            sum += x;
        }
    }
    if npos == 0 {
        bail!("no positive probabilities");
    }
    for x in p.iter_mut() {
        *x /= sum;
    }
    Ok(())
}

/// `rmultinom(1, size, prob)`: R-level FixupProb, then nmath `rmultinom` with
/// `long double` bookkeeping.
pub fn rmultinom(rng: &mut RRng, size: i32, prob_in: &[f64]) -> Result<Vec<i32>> {
    let mut prob = prob_in.to_vec();
    fixup_prob(&mut prob)?;
    let k_len = prob.len();
    let mut rn = vec![0i32; k_len];
    let mut p_tot = LD::ZERO;
    for &pp in prob.iter() {
        if !pp.is_finite() || pp < 0. || pp > 1. {
            bail!("rmultinom: invalid probability");
        }
        p_tot = p_tot.add_f64(pp);
    }
    if p_tot.sub(LD::from_f64(1.0)).to_f64().abs() > 1e-7 {
        bail!("rbinom: probability sum should be 1, but is {}", p_tot.to_f64());
    }
    let mut n = size;
    if n == 0 {
        return Ok(rn);
    }
    if k_len == 1 && p_tot.eq_f64(0.) {
        return Ok(rn);
    }
    for k in 0..k_len - 1 {
        if prob[k] != 0. {
            let pp = LD::from_f64(prob[k]).div(p_tot).to_f64();
            rn[k] = if pp < 1. { rbinom(rng, n as f64, pp) as i32 } else { n };
            n -= rn[k];
        } else {
            rn[k] = 0;
        }
        if n <= 0 {
            return Ok(rn);
        }
        p_tot = p_tot.sub(LD::from_f64(prob[k]));
    }
    rn[k_len - 1] = n;
    Ok(rn)
}

/// `rbits(bits)` (main/RNG.c).
#[inline]
fn rbits(rng: &mut RRng, bits: i32) -> f64 {
    let mut v: u64 = 0;
    let mut n = 0;
    while n <= bits {
        let v1 = (rng.unif_rand() * 65536.0).floor() as i32;
        v = v.wrapping_mul(65536).wrapping_add(v1 as u64);
        n += 16;
    }
    (v & ((1u64 << bits) - 1)) as f64
}

/// `R_unif_index(dn)` with `sample.kind = "Rejection"` (R >= 3.6.0 default).
#[inline]
pub fn unif_index(rng: &mut RRng, dn: f64) -> f64 {
    if dn <= 0. {
        return 0.0;
    }
    unif_index_bits(rng, dn, log2(dn).ceil() as i32)
}

/// [`unif_index`] for `dn > 0`, with `bits = ceil(log2(dn))` (libm's `log2`) computed
/// by the caller: it depends only on `dn`, so a sampler computes it once.
#[inline]
fn unif_index_bits(rng: &mut RRng, dn: f64, bits: i32) -> f64 {
    loop {
        let dv = rbits(rng, bits);
        if !(dn <= dv) {
            return dv;
        }
    }
}

/// `revsort(a, ib, n)` (main/sort.c): heapsort into descending order, permuting `ib` alongside.
fn revsort(a0: &mut [f64], ib0: &mut [i32]) {
    let n = a0.len();
    if n <= 1 {
        return;
    }
    // 1-based indexing as in the C code
    let a = |i: usize| i - 1;
    let mut l = (n >> 1) + 1;
    let mut ir = n;
    loop {
        let ra;
        let ii;
        if l > 1 {
            l -= 1;
            ra = a0[a(l)];
            ii = ib0[a(l)];
        } else {
            ra = a0[a(ir)];
            ii = ib0[a(ir)];
            a0[a(ir)] = a0[a(1)];
            ib0[a(ir)] = ib0[a(1)];
            ir -= 1;
            if ir == 1 {
                a0[a(1)] = ra;
                ib0[a(1)] = ii;
                return;
            }
        }
        let mut i = l;
        let mut j = l << 1;
        while j <= ir {
            if j < ir && a0[a(j)] > a0[a(j + 1)] {
                j += 1;
            }
            if ra > a0[a(j)] {
                a0[a(i)] = a0[a(j)];
                ib0[a(i)] = ib0[a(j)];
                i = j;
                j += i;
            } else {
                j = ir + 1;
            }
        }
        a0[a(i)] = ra;
        ib0[a(i)] = ii;
    }
}

/// Precomputed sampler equivalent to `sample.int(n, k, replace = TRUE, prob)`.
/// It builds the tables once (as `do_sample` does per call) and then draws
/// one value at a time, consuming the RNG exactly as the C loop does.
pub enum Sampler {
    Walker {
        n: i32,
        bits: i32,
        q: Vec<f64>,
        a: Vec<i32>,
    },
    Inversion {
        cum: Vec<f64>,
        perm: Vec<i32>,
    },
}

impl Sampler {
    pub fn new(prob_in: &[f64]) -> Result<Sampler> {
        let n = prob_in.len();
        let mut p = prob_in.to_vec();
        fixup_prob(&mut p)?;
        let ni = n as i32;
        let nc = p.iter().filter(|&&x| ni as f64 * x > 0.1).count();
        if nc > 200 {
            // walker_ProbSampleReplace
            let mut hl = vec![0usize; n];
            let mut q = vec![0f64; n];
            let mut a = vec![0i32; n]; // R leaves unassigned entries uninitialised; they are never read for valid input.
            let mut h = 0usize; // H pointer (index into hl)
            let mut lp = n; // L pointer (index into hl), filled downwards
            for i in 0..n {
                q[i] = p[i] * n as f64;
                if q[i] < 1. {
                    hl[h] = i;
                    h += 1;
                } else {
                    lp -= 1;
                    hl[lp] = i;
                }
            }
            if h > 0 && lp < n {
                for k in 0..n - 1 {
                    let i = hl[k];
                    let j = hl[lp];
                    a[i] = j as i32;
                    q[j] += q[i] - 1.;
                    if q[j] < 1. {
                        lp += 1;
                    }
                    if lp >= n {
                        break;
                    }
                }
            }
            for (i, qi) in q.iter_mut().enumerate() {
                *qi += i as f64;
            }
            // n >= 1 here (nc > 200), so unif_index's `dn <= 0` branch never applies.
            Ok(Sampler::Walker {
                n: ni,
                bits: log2(ni as f64).ceil() as i32,
                q,
                a,
            })
        } else {
            // ProbSampleReplace
            let mut perm: Vec<i32> = (1..=ni).collect();
            revsort(&mut p, &mut perm);
            for i in 1..n {
                p[i] += p[i - 1];
            }
            Ok(Sampler::Inversion { cum: p, perm })
        }
    }

    /// One draw (1-based result, like R).
    #[inline]
    pub fn draw(&self, rng: &mut RRng) -> i32 {
        match self {
            Sampler::Walker { n, bits, q, a } => {
                let k = unif_index_bits(rng, *n as f64, *bits) as usize;
                let ru = k as f64 + rng.unif_rand();
                if ru < q[k] { k as i32 + 1 } else { a[k] + 1 }
            }
            Sampler::Inversion { cum, perm } => {
                let ru = rng.unif_rand();
                let nm1 = cum.len() - 1;
                let mut j = 0;
                while j < nm1 {
                    if ru <= cum[j] {
                        break;
                    }
                    j += 1;
                }
                perm[j]
            }
        }
    }
}

/// `runif(1)` with min = 0, max = 1: `0 + (1 - 0) * u`.
#[inline]
pub fn runif01(rng: &mut RRng) -> f64 {
    loop {
        let u = rng.unif_rand();
        if !(u <= 0. || u >= 1.) {
            return 0. + (1. - 0.) * u;
        }
    }
}
