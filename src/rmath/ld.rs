//! Emulation of C `long double` arithmetic as R uses it on x86_64 Linux:
//! the x87 80-bit extended format (64-bit significand), round-to-nearest-even.
//!
//! R accumulates in `LDOUBLE` inside `sum()`, `mean()`, `cumsum()` and
//! `rmultinom()`. Those sums decide sampling thresholds, so byte-exact output
//! needs exact emulation. `rustc_apfloat` (a port of LLVM's APFloat) provides
//! IEEE-conformant x87 extended arithmetic in portable Rust. On x86_64 the
//! test module cross-checks it against the real x87 FPU.

use rustc_apfloat::ieee::{Double, X87DoubleExtended};
use rustc_apfloat::{Float, FloatConvert};

#[derive(Clone, Copy, Debug)]
pub struct LD(X87DoubleExtended);

#[inline]
fn d(x: f64) -> Double {
    Double::from_bits(x.to_bits() as u128)
}

impl LD {
    pub const ZERO: LD = LD(X87DoubleExtended::ZERO);

    /// `(long double) x`: exact widening.
    #[inline]
    pub fn from_f64(x: f64) -> LD {
        let mut loses = false;
        LD(d(x).convert(&mut loses).value)
    }
    /// `(long double) n` for an integer (exact for |n| < 2^64).
    #[inline]
    pub fn from_i64(n: i64) -> LD {
        LD(X87DoubleExtended::from_i128(n as i128).value)
    }
    /// `(double) x`: round to nearest even.
    #[inline]
    pub fn to_f64(self) -> f64 {
        let mut loses = false;
        let r: Double = self.0.convert(&mut loses).value;
        f64::from_bits(r.to_bits() as u64)
    }
    #[inline]
    pub fn add(self, o: LD) -> LD {
        LD((self.0 + o.0).value)
    }
    #[inline]
    pub fn sub(self, o: LD) -> LD {
        LD((self.0 - o.0).value)
    }
    #[inline]
    pub fn mul(self, o: LD) -> LD {
        LD((self.0 * o.0).value)
    }
    #[inline]
    pub fn div(self, o: LD) -> LD {
        match div_normal(self.0.to_bits(), o.0.to_bits()) {
            Some(bits) => LD(X87DoubleExtended::from_bits(bits)),
            None => self.div_apfloat(o),
        }
    }
    /// Division by `rustc_apfloat` (bit-serial, but complete: zeros, subnormals, infinities,
    /// NaNs, overflow and underflow).
    #[inline]
    pub fn div_apfloat(self, o: LD) -> LD {
        LD((self.0 / o.0).value)
    }
    #[inline]
    pub fn add_f64(self, x: f64) -> LD {
        self.add(LD::from_f64(x))
    }
    #[inline]
    pub fn ne_zero(self) -> bool {
        !self.0.is_zero()
    }
    #[inline]
    pub fn is_finite(self) -> bool {
        self.0.is_finite()
    }
    #[inline]
    pub fn is_nan(self) -> bool {
        self.0.is_nan()
    }
    /// Raw 80-bit pattern (for tests).
    pub fn to_bits80(self) -> u128 {
        self.0.to_bits()
    }
    pub fn from_bits80(b: u128) -> LD {
        LD(X87DoubleExtended::from_bits(b))
    }
    /// `a > b` comparisons as C does them on long double.
    #[inline]
    pub fn gt_f64(self, x: f64) -> bool {
        self.0 > LD::from_f64(x).0
    }
    #[inline]
    pub fn lt_f64(self, x: f64) -> bool {
        self.0 < LD::from_f64(x).0
    }
    #[inline]
    pub fn eq_f64(self, x: f64) -> bool {
        self.0 == LD::from_f64(x).0
    }
}

const EXP_MASK: u128 = 0x7fff << 64;
const INT_BIT: u64 = 1 << 63;

/// Correctly rounded (to nearest, ties to even) x87 extended division `a / b` of raw
/// 80-bit patterns, for the common case: both operands normal, and a normal result.
/// Returns None otherwise; the caller then uses `rustc_apfloat`.
///
/// With significands `ma`, `mb` in [2^63, 2^64), the quotient's 64-bit significand is
/// `q = floor(ma * 2^63 / mb)` if `ma >= mb` (else `floor(ma * 2^64 / mb)`, one binade
/// lower); the round bit and the sticky bit come from the remainder.
#[inline]
fn div_normal(a: u128, b: u128) -> Option<u128> {
    let (ea, eb) = (((a & EXP_MASK) >> 64) as i32, ((b & EXP_MASK) >> 64) as i32);
    let (ma, mb) = (a as u64, b as u64);
    // normal: exponent neither all zeros nor all ones, explicit integer bit set
    if !(1..=0x7ffe).contains(&ea) || !(1..=0x7ffe).contains(&eb) || ma & INT_BIT == 0 || mb & INT_BIT == 0 {
        return None;
    }
    let (num, mut e) = if ma >= mb {
        ((ma as u128) << 63, ea - eb + 16383)
    } else {
        ((ma as u128) << 64, ea - eb + 16382)
    };
    let (q, r) = (num / mb as u128, num % mb as u128);
    let mut q = q as u64; // in [2^63, 2^64)
    let r2 = r << 1;
    let round = r2 >= mb as u128;
    let sticky = r2 != mb as u128 && r != 0;
    if round && (sticky || q & 1 == 1) {
        q = q.wrapping_add(1);
        if q == 0 {
            q = INT_BIT;
            e += 1;
        }
    }
    if !(1..=0x7ffe).contains(&e) {
        return None;
    }
    let sign = (a ^ b) & (1 << 79);
    Some(sign | ((e as u128) << 64) | q as u128)
}

#[cfg(test)]
mod div_tests {
    use super::*;

    struct X(u64);
    impl X {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
    }

    /// The fast division equals `rustc_apfloat` bit for bit, over random 80-bit patterns
    /// (all classes, including unnormals and pseudo-denormals), random normal significands
    /// with nearby exponents, and significands chosen to make the quotient a tie or nearly one.
    #[test]
    fn fast_div_matches_apfloat() {
        let mut x = X(0x2545F4914F6CDD1D);
        let mut fast = 0usize;
        for i in 0..3_000_000u64 {
            let (a, b) = match i % 4 {
                0 => (
                    x.next() as u128 | ((x.next() as u128 & 0xffff) << 64),
                    x.next() as u128 | ((x.next() as u128 & 0xffff) << 64),
                ),
                1 => {
                    let ea = 16383 + (x.next() % 200) as u128 - 100;
                    let eb = 16383 + (x.next() % 200) as u128 - 100;
                    (
                        (ea << 64) | (x.next() | INT_BIT) as u128 | ((x.next() as u128 & 1) << 79),
                        (eb << 64) | (x.next() | INT_BIT) as u128,
                    )
                }
                2 => {
                    // b's significand has few bits, so ma/mb often terminates within 65 bits (ties)
                    let mb = (INT_BIT | ((x.next() % 64) << 57)) as u128;
                    let k = x.next() % 4096;
                    let ma = ((mb as u64).wrapping_mul(k | 1) | INT_BIT) as u128;
                    ((16383u128 << 64) | ma, (16383u128 << 64) | mb)
                }
                _ => {
                    // exponents near the overflow / underflow limits
                    let ea = if x.next().is_multiple_of(2) {
                        0x7ffe - (x.next() % 3) as u128
                    } else {
                        1 + (x.next() % 3) as u128
                    };
                    let eb = 16383 + (x.next() % 5) as u128 - 2;
                    let eb = if x.next().is_multiple_of(2) {
                        eb
                    } else {
                        0x7ffe - eb + 1
                    };
                    (
                        (ea << 64) | (x.next() | INT_BIT) as u128,
                        (eb << 64) | (x.next() | INT_BIT) as u128,
                    )
                }
            };
            let (la, lb) = (LD::from_bits80(a), LD::from_bits80(b));
            let want = la.div_apfloat(lb);
            let got = la.div(lb);
            if div_normal(a, b).is_some() {
                fast += 1;
            }
            let (w, g) = (want.to_bits80(), got.to_bits80());
            assert!(
                w == g || (want.is_nan() && got.is_nan()),
                "{a:#x} / {b:#x}: apfloat {w:#x}, fast {g:#x}"
            );
        }
        assert!(fast > 1_500_000, "fast path taken only {fast} times");
    }
}

#[cfg(all(test, target_arch = "x86_64"))]
mod x87_crosscheck {
    use super::*;
    use std::arch::asm;

    fn to_mem(x: LD) -> [u8; 16] {
        let b = x.to_bits80();
        let mut m = [0u8; 16];
        m[..10].copy_from_slice(&b.to_le_bytes()[..10]);
        m
    }
    fn from_mem(m: [u8; 16]) -> LD {
        let mut b = [0u8; 16];
        b[..10].copy_from_slice(&m[..10]);
        LD::from_bits80(u128::from_le_bytes(b))
    }
    fn hw(op: u8, a: LD, b: LD) -> LD {
        let ma = to_mem(a);
        let mb = to_mem(b);
        let mut r = [0u8; 16];
        unsafe {
            match op {
                0 => asm!("fld tbyte ptr [{a}]", "fld tbyte ptr [{b}]", "faddp st(1), st", "fstp tbyte ptr [{r}]",
                    a = in(reg) ma.as_ptr(), b = in(reg) mb.as_ptr(), r = in(reg) r.as_mut_ptr(),
                    out("st(0)") _, out("st(1)") _),
                1 => asm!("fld tbyte ptr [{a}]", "fld tbyte ptr [{b}]", "fsubp st(1), st", "fstp tbyte ptr [{r}]",
                    a = in(reg) ma.as_ptr(), b = in(reg) mb.as_ptr(), r = in(reg) r.as_mut_ptr(),
                    out("st(0)") _, out("st(1)") _),
                _ => asm!("fld tbyte ptr [{a}]", "fld tbyte ptr [{b}]", "fdivp st(1), st", "fstp tbyte ptr [{r}]",
                    a = in(reg) ma.as_ptr(), b = in(reg) mb.as_ptr(), r = in(reg) r.as_mut_ptr(),
                    out("st(0)") _, out("st(1)") _),
            }
        }
        from_mem(r)
    }
    fn hw_to_f64(a: LD) -> f64 {
        let ma = to_mem(a);
        let mut r = 0f64;
        unsafe {
            asm!("fld tbyte ptr [{a}]", "fstp qword ptr [{r}]", a = in(reg) ma.as_ptr(), r = in(reg) &mut r as *mut f64, out("st(0)") _);
        }
        r
    }

    /// xorshift for test inputs
    struct X(u64);
    impl X {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn f(&mut self) -> f64 {
            // mix of magnitudes typical for probabilities and sums
            let m = (self.next() >> 11) as f64 / (1u64 << 53) as f64;
            let e = (self.next() % 60) as i32 - 50;
            let s = if self.next().is_multiple_of(7) { -1.0 } else { 1.0 };
            s * m * 2f64.powi(e)
        }
    }

    #[test]
    fn apfloat_matches_x87_hardware() {
        let mut x = X(0x9E3779B97F4A7C15);
        for _ in 0..200_000 {
            // build a non-trivial long double accumulator
            let mut acc = LD::ZERO;
            let mut hacc = LD::ZERO;
            for _ in 0..8 {
                let v = LD::from_f64(x.f());
                let op = (x.next() % 3) as u8;
                let (sw, hw_) = match op {
                    0 => (acc.add(v), hw(0, hacc, v)),
                    1 => (acc.sub(v), hw(1, hacc, v)),
                    _ => {
                        if v.to_f64() == 0.0 {
                            continue;
                        }
                        (acc.div(v), hw(2, hacc, v))
                    }
                };
                acc = sw;
                hacc = hw_;
                assert_eq!(acc.to_bits80(), hacc.to_bits80(), "op {op} mismatch");
                assert_eq!(acc.to_f64().to_bits(), hw_to_f64(hacc).to_bits(), "to_f64 mismatch");
            }
        }
    }
}
