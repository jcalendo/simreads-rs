//! R vector reductions that accumulate in `long double`
//! (main/summary.c `rsum`, `real_mean`; main/cum.c `cumsum`).

use super::ld::LD;

/// `sum(x)` for a double vector without NAs (`rsum`).
pub fn r_sum(x: &[f64]) -> f64 {
    let mut s = LD::ZERO;
    for &v in x {
        s = s.add_f64(v);
    }
    if s.gt_f64(f64::MAX) {
        f64::INFINITY
    } else if s.lt_f64(-f64::MAX) {
        f64::NEG_INFINITY
    } else {
        s.to_f64()
    }
}

/// `mean(x)` for a double vector (`real_mean`, two-pass with long double).
pub fn r_mean(x: &[f64]) -> f64 {
    let n = x.len() as i64;
    let nl = LD::from_i64(n);
    let mut s = LD::ZERO;
    for &v in x {
        s = s.add_f64(v);
    }
    let finite_s = s.to_f64().is_finite();
    if finite_s {
        s = s.div(nl);
    } else {
        // s += dx[k]/n : the division is double / (double) n
        s = LD::ZERO;
        for &v in x {
            s = s.add_f64(v / n as f64);
        }
    }
    if finite_s && s.to_f64().is_finite() {
        let mut t = LD::ZERO;
        for &v in x {
            t = t.add(LD::from_f64(v).sub(s));
        }
        s = s.add(t.div(nl));
    } else if s.to_f64().is_finite() {
        // "was infinite: more careful": t += (dx[k] - s)/n in long double
        let mut t = LD::ZERO;
        for &v in x {
            t = t.add(LD::from_f64(v).sub(s).div(nl));
        }
        s = s.add(t);
    }
    s.to_f64()
}

/// `cumsum(x)` for a double vector.
pub fn r_cumsum(x: &[f64]) -> Vec<f64> {
    let mut s = LD::ZERO;
    x.iter()
        .map(|&v| {
            s = s.add_f64(v);
            s.to_f64()
        })
        .collect()
}
