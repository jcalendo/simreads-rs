//! `dgamma(x, shape, scale, log = TRUE)` exactly as R 4.6.2 computes it
//! (nmath/dgamma.c, dpois.c `dpois_raw`, bd0.c `ebd0`, stirlerr.c,
//! pgamma.c `log1pmx`/`logcf`/`lgamma1p`, gamma.c `gammafn`, chebyshev.c).
//!
//! Some branches need R's `lgammafn` for arguments outside (0, 10]. They are
//! unreachable for any valid `simReads` fragment-length setting, and they fail
//! loudly, not approximately.

use super::bd0_scale::BD0_SCALE_BITS;
use super::libm::{frexp, ldexp, lgamma, log, log1p, sqrt};
use anyhow::{Result, bail};

const DBL_MIN: f64 = f64::MIN_POSITIVE;
const M_2PI: f64 = 6.283185307179586476925286766559;
const M_LN2: f64 = 0.693147180559945309417232121458;
const M_LN_2PI: f64 = 1.837877066409345483560659472811;
const M_LN_SQRT_2PI: f64 = 0.918938533204672741780329736406;
const M_SQRT_2PI: f64 = 2.50662827463100050241576528481104525301;
const X_LRG: f64 = 2.86111748575702815380240589208115399625e+307;

#[inline]
fn bd0_scale(i: usize, j: usize) -> f64 {
    f32::from_bits(BD0_SCALE_BITS[i][j]) as f64
}

/// `logcf` (pgamma.c)
fn logcf(x: f64, i: f64, d: f64, eps: f64) -> f64 {
    let scalefactor: f64 = {
        let s = 4294967296.0f64;
        let s2 = s * s;
        let s4 = s2 * s2;
        s4 * s4
    };
    let mut c1 = 2. * d;
    let mut c2 = i + d;
    let mut c4 = c2 + d;
    let mut a1 = c2;
    let mut b1 = i * (c2 - i * x);
    let mut b2 = d * d * x;
    let mut a2 = c4 * c2 - b2;
    b2 = c4 * b1 - i * b2;
    while (a2 * b1 - a1 * b2).abs() > (eps * b1 * b2).abs() {
        let mut c3 = c2 * c2 * x;
        c2 += d;
        c4 += d;
        a1 = c4 * a2 - c3 * a1;
        b1 = c4 * b2 - c3 * b1;

        c3 = c1 * c1 * x;
        c1 += d;
        c4 += d;
        a2 = c4 * a1 - c3 * a2;
        b2 = c4 * b1 - c3 * b2;

        if b2.abs() > scalefactor {
            a1 /= scalefactor;
            b1 /= scalefactor;
            a2 /= scalefactor;
            b2 /= scalefactor;
        } else if b2.abs() < 1. / scalefactor {
            a1 *= scalefactor;
            b1 *= scalefactor;
            a2 *= scalefactor;
            b2 *= scalefactor;
        }
    }
    a2 / b2
}

/// `log1pmx(x) = log(1+x) - x` (pgamma.c)
pub fn log1pmx(x: f64) -> f64 {
    const MIN_LOG1_VALUE: f64 = -0.79149064;
    if x > 1. || x < MIN_LOG1_VALUE {
        log1p(x) - x
    } else {
        let r = x / (2. + x);
        let y = r * r;
        if x.abs() < 1e-2 {
            let two = 2.0f64;
            r * ((((two / 9. * y + two / 7.) * y + two / 5.) * y + two / 3.) * y - x)
        } else {
            r * (2. * y * logcf(y, 3., 2., 1e-14) - x)
        }
    }
}

const GAMCS: [f64; 42] = [
    0.8571195590989331421920062399942e-2,
    0.4415381324841006757191315771652e-2,
    0.5685043681599363378632664588789e-1,
    -0.4219835396418560501012500186624e-2,
    0.1326808181212460220584006796352e-2,
    -0.1893024529798880432523947023886e-3,
    0.3606925327441245256578082217225e-4,
    -0.6056761904460864218485548290365e-5,
    0.1055829546302283344731823509093e-5,
    -0.1811967365542384048291855891166e-6,
    0.3117724964715322277790254593169e-7,
    -0.5354219639019687140874081024347e-8,
    0.9193275519859588946887786825940e-9,
    -0.1577941280288339761767423273953e-9,
    0.2707980622934954543266540433089e-10,
    -0.4646818653825730144081661058933e-11,
    0.7973350192007419656460767175359e-12,
    -0.1368078209830916025799499172309e-12,
    0.2347319486563800657233471771688e-13,
    -0.4027432614949066932766570534699e-14,
    0.6910051747372100912138336975257e-15,
    -0.1185584500221992907052387126192e-15,
    0.2034148542496373955201026051932e-16,
    -0.3490054341717405849274012949108e-17,
    0.5987993856485305567135051066026e-18,
    -0.1027378057872228074490069778431e-18,
    0.1762702816060529824942759660748e-19,
    -0.3024320653735306260958772112042e-20,
    0.5188914660218397839717833550506e-21,
    -0.8902770842456576692449251601066e-22,
    0.1527474068493342602274596891306e-22,
    -0.2620731256187362900257328332799e-23,
    0.4496464047830538670331046570666e-24,
    -0.7714712731336877911703901525333e-25,
    0.1323635453126044036486572714666e-25,
    -0.2270999412942928816702313813333e-26,
    0.3896418998003991449320816639999e-27,
    -0.6685198115125953327792127999999e-28,
    0.1146998663140024384347613866666e-28,
    -0.1967938586345134677295103999999e-29,
    0.3376448816585338090334890666666e-30,
    -0.5793070335782135784625493333333e-31,
];
const NGAM: usize = 22;

fn chebyshev_eval(x: f64, a: &[f64], n: usize) -> f64 {
    let twox = x * 2.;
    let (mut b0, mut b1, mut b2) = (0f64, 0f64, 0f64);
    for i in 1..=n {
        b2 = b1;
        b1 = b0;
        b0 = twox * b1 - b2 + a[n - i];
    }
    (b0 - b2) * 0.5
}

/// `gammafn(x)` restricted to 0 < x <= 10 (the only region reachable here).
fn gammafn_small(x: f64) -> Result<f64> {
    if !(x > 0. && x <= 10.) {
        bail!("internal: gammafn({x}) outside the supported region (0, 10]");
    }
    let mut n = x as i32;
    let y = x - n as f64;
    n -= 1;
    let mut value = chebyshev_eval(y * 2. - 1., &GAMCS, NGAM) + 0.9375;
    if n == 0 {
        return Ok(value);
    }
    // n > 0: gamma(x) for 2 <= x <= 10
    for i in 1..=n {
        value *= y + i as f64;
    }
    Ok(value)
}

/// `lgammafn(x)` restricted to 1e-306 <= x <= 10.
fn lgammafn_small(x: f64) -> Result<f64> {
    let y = x.abs();
    if x <= 0. || y < 1e-306 || y > 10. {
        bail!(
            "unsupported parameter region: R's lgammafn({x}) would be needed; simreads does not implement it. \
             Use Rsubread::simReads() for this setting."
        );
    }
    Ok(log(gammafn_small(x)?.abs()))
}

/// `lgamma1p(a) = log(gamma(a+1))` (pgamma.c)
fn lgamma1p(a: f64) -> Result<f64> {
    if a.abs() >= 0.5 {
        return lgammafn_small(a + 1.);
    }
    const EULERS_CONST: f64 = 0.5772156649015328606065120900824024;
    const N: usize = 40;
    const COEFFS: [f64; 40] = [
        0.3224670334241132182362075833230126e-0,
        0.6735230105319809513324605383715000e-1,
        0.2058080842778454787900092413529198e-1,
        0.7385551028673985266273097291406834e-2,
        0.2890510330741523285752988298486755e-2,
        0.1192753911703260977113935692828109e-2,
        0.5096695247430424223356548135815582e-3,
        0.2231547584535793797614188036013401e-3,
        0.9945751278180853371459589003190170e-4,
        0.4492623673813314170020750240635786e-4,
        0.2050721277567069155316650397830591e-4,
        0.9439488275268395903987425104415055e-5,
        0.4374866789907487804181793223952411e-5,
        0.2039215753801366236781900709670839e-5,
        0.9551412130407419832857179772951265e-6,
        0.4492469198764566043294290331193655e-6,
        0.2120718480555466586923135901077628e-6,
        0.1004322482396809960872083050053344e-6,
        0.4769810169363980565760193417246730e-7,
        0.2271109460894316491031998116062124e-7,
        0.1083865921489695409107491757968159e-7,
        0.5183475041970046655121248647057669e-8,
        0.2483674543802478317185008663991718e-8,
        0.1192140140586091207442548202774640e-8,
        0.5731367241678862013330194857961011e-9,
        0.2759522885124233145178149692816341e-9,
        0.1330476437424448948149715720858008e-9,
        0.6422964563838100022082448087644648e-10,
        0.3104424774732227276239215783404066e-10,
        0.1502138408075414217093301048780668e-10,
        0.7275974480239079662504549924814047e-11,
        0.3527742476575915083615072228655483e-11,
        0.1711991790559617908601084114443031e-11,
        0.8315385841420284819798357793954418e-12,
        0.4042200525289440065536008957032895e-12,
        0.1966475631096616490411045679010286e-12,
        0.9573630387838555763782200936508615e-13,
        0.4664076026428374224576492565974577e-13,
        0.2273736960065972320633279596737272e-13,
        0.1109139947083452201658320007192334e-13,
    ];
    const C: f64 = 0.2273736845824652515226821577978691e-12;
    let mut lgam = C * logcf(-a / 2., (N + 2) as f64, 1., 1e-14);
    for i in (0..N).rev() {
        lgam = COEFFS[i] - a * lgam;
    }
    Ok((a * lgam - EULERS_CONST) * a - log1pmx(a))
}

const S0: f64 = 0.083333333333333333333;
const S1: f64 = 0.00277777777777777777778;
const S2: f64 = 0.00079365079365079365079365;
const S3: f64 = 0.000595238095238095238095238;
const S4: f64 = 0.0008417508417508417508417508;
const S5: f64 = 0.0019175269175269175269175262;
const S6: f64 = 0.0064102564102564102564102561;
const S7: f64 = 0.029550653594771241830065352;
const S8: f64 = 0.17964437236883057316493850;
const S9: f64 = 1.3924322169059011164274315;
const S10: f64 = 13.402864044168391994478957;
const S11: f64 = 156.84828462600201730636509;
const S12: f64 = 2193.1033333333333333333333;
const S13: f64 = 36108.771253724989357173269;
const S14: f64 = 691472.26885131306710839498;
const S15: f64 = 15238221.539407416192283370;
const S16: f64 = 382900751.39141414141414141;

const SFERR_HALVES: [f64; 31] = [
    0.0,
    0.1534264097200273452913848,
    0.0810614667953272582196702,
    0.0548141210519176538961390,
    0.0413406959554092940938221,
    0.03316287351993628748511048,
    0.02767792568499833914878929,
    0.02374616365629749597132920,
    0.02079067210376509311152277,
    0.01848845053267318523077934,
    0.01664469118982119216319487,
    0.01513497322191737887351255,
    0.01387612882307074799874573,
    0.01281046524292022692424986,
    0.01189670994589177009505572,
    0.01110455975820691732662991,
    0.010411265261972096497478567,
    0.009799416126158803298389475,
    0.009255462182712732917728637,
    0.008768700134139385462952823,
    0.008330563433362871256469318,
    0.007934114564314020547248100,
    0.007573675487951840794972024,
    0.007244554301320383179543912,
    0.006942840107209529865664152,
    0.006665247032707682442354394,
    0.006408994188004207068439631,
    0.006171712263039457647532867,
    0.005951370112758847735624416,
    0.005746216513010115682023589,
    0.005554733551962801371038690,
];

/// `stirlerr(n)` (stirlerr.c, R 4.6.2). The polynomial expressions are copied
/// verbatim from the C source (their syntax is identical in Rust).
#[rustfmt::skip]
pub fn stirlerr(n: f64) -> Result<f64> {
    if n <= 23.5 {
        let nn = n + n;
        if n <= 15. && nn == (nn as i32) as f64 {
            return Ok(SFERR_HALVES[nn as i32 as usize]);
        }
        if n <= 5.25 {
            if n >= 1. {
                let l_n = log(n);
                return Ok(lgamma(n) + n * (1. - l_n) + ldexp(l_n - M_LN_2PI, -1));
            } else {
                return Ok(lgamma1p(n)? - (n + 0.5) * log(n) + n - M_LN_SQRT_2PI);
            }
        }
        let nn = n * n;
        if n > 12.8 { return Ok((S0-(S1-(S2-(S3-(S4-(S5 -S6/nn)/nn)/nn)/nn)/nn)/nn)/n); }
        if n > 12.3 { return Ok((S0-(S1-(S2-(S3-(S4-(S5-(S6 -S7/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n); }
        if n >  8.9 { return Ok((S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7 -S8/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n); }
        if n >  7.3 { return Ok((S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9-S10/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n); }
        if n >  6.6 { return Ok((S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9-(S10-(S11-S12/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n); }
        if n >  6.1 { return Ok((S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9-(S10-(S11-(S12-(S13-S14/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n); }
        Ok((S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9-(S10-(S11-(S12-(S13-(S14-(S15-S16/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n)
    } else {
        let nn = n * n;
        if n > 15.7e6 { return Ok(S0/n); }
        if n > 6180. { return Ok((S0 -S1/nn)/n); }
        if n > 205. { return Ok((S0-(S1 -S2/nn)/nn)/n); }
        if n > 86. { return Ok((S0-(S1-(S2 -S3/nn)/nn)/nn)/n); }
        if n > 27. { return Ok((S0-(S1-(S2-(S3 -S4/nn)/nn)/nn)/nn)/n); }
        Ok((S0-(S1-(S2-(S3-(S4 -S5/nn)/nn)/nn)/nn)/nn)/n)
    }
}

/// `ebd0(x, M, &yh, &yl)` (bd0.c)
pub fn ebd0(x: f64, m: f64) -> (f64, f64) {
    const SB: i32 = 10;
    let s = (1u32 << SB) as f64;
    const N: i32 = 128;
    let (mut yh, mut yl) = (0f64, 0f64);
    if x == m {
        return (yh, yl);
    }
    if x == 0. {
        return (m, yl);
    }
    if m == 0. {
        return (f64::INFINITY, yl);
    }
    if m / x == f64::INFINITY {
        return (m, yl);
    }
    let (r, e) = frexp(m / x);
    if M_LN2 * (-(e as f64)) > 1. + f64::MAX / x {
        return (f64::INFINITY, yl);
    }
    let i = ((r - 0.5) * (2 * N) as f64 + 0.5).floor() as i32;
    let f = (s / (0.5 + i as f64 / (2.0 * N as f64)) + 0.5).floor();
    let fg = ldexp(f, -(e + SB));
    if fg == f64::INFINITY {
        return (fg, yl);
    }
    // ADD1(d): d1 = floor(d + 0.5); d2 = d - d1; yh += d1; yl += d2;
    #[inline]
    fn add1(yh: &mut f64, yl: &mut f64, d: f64) {
        let d1 = (d + 0.5).floor();
        let d2 = d - d1;
        *yh += d1;
        *yl += d2;
    }
    add1(&mut yh, &mut yl, -x * log1pmx((m * fg - x) / x));
    if fg == 1. {
        return (yh, yl);
    }
    let iu = i as usize;
    for j in 0..4 {
        add1(&mut yh, &mut yl, x * bd0_scale(iu, j));
        add1(&mut yh, &mut yl, -x * bd0_scale(0, j) * e as f64);
        if !yh.is_finite() {
            return (f64::INFINITY, 0.);
        }
    }
    add1(&mut yh, &mut yl, m);
    add1(&mut yh, &mut yl, -m * fg);
    (yh, yl)
}

/// `dpois_raw(x, lambda, give_log = TRUE)` (dpois.c)
fn dpois_raw_log(x: f64, lambda: f64) -> Result<f64> {
    if lambda == 0. {
        return Ok(if x == 0. { 0. } else { f64::NEG_INFINITY });
    }
    if !lambda.is_finite() {
        return Ok(f64::NEG_INFINITY);
    }
    if x < 0. {
        return Ok(f64::NEG_INFINITY);
    }
    if x <= lambda * DBL_MIN {
        return Ok(-lambda);
    }
    if lambda < x * DBL_MIN {
        if !x.is_finite() {
            return Ok(f64::NEG_INFINITY);
        }
        bail!(
            "unsupported parameter region in dgamma (lambda < x * DBL_MIN); use Rsubread::simReads() for this setting"
        );
    }
    let (yh, mut yl) = ebd0(x, lambda);
    yl += stirlerr(x)?;
    let lrg_x = x >= X_LRG;
    let r = if lrg_x { M_SQRT_2PI * sqrt(x) } else { M_2PI * x };
    Ok(-yl - yh - if lrg_x { log(r) } else { 0.5 * log(r) })
}

/// `dgamma(x, shape, scale, log = TRUE)`
pub fn dgamma_log(x: f64, shape: f64, scale: f64) -> Result<f64> {
    if x.is_nan() || shape.is_nan() || scale.is_nan() {
        return Ok(x + shape + scale);
    }
    if shape < 0. || scale <= 0. {
        return Ok(f64::NAN);
    }
    if x < 0. {
        return Ok(f64::NEG_INFINITY);
    }
    if shape == 0. {
        return Ok(if x == 0. { f64::INFINITY } else { f64::NEG_INFINITY });
    }
    if x == 0. {
        if shape < 1. {
            return Ok(f64::INFINITY);
        }
        if shape > 1. {
            return Ok(f64::NEG_INFINITY);
        }
        return Ok(-log(scale));
    }
    if shape < 1. {
        let pr = dpois_raw_log(shape, x / scale)?;
        let t = shape / x;
        return Ok(pr + if t.is_finite() { log(t) } else { log(shape) - log(x) });
    }
    let pr = dpois_raw_log(shape - 1., x / scale)?;
    Ok(pr - log(scale))
}
