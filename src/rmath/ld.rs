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
