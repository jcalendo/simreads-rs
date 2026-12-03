//! Direct bindings to the platform C math library (glibc libm on Linux).
//!
//! R calls these same functions. Binding them explicitly, not through Rust's
//! `f64` methods, guarantees bit-identical results to R on the same machine:
//! the same shared library and the same ifunc variant selection, with no
//! compiler-side constant folding or reimplementation.

unsafe extern "C" {
    #[link_name = "exp"]
    fn c_exp(x: f64) -> f64;
    #[link_name = "log"]
    fn c_log(x: f64) -> f64;
    #[link_name = "log1p"]
    fn c_log1p(x: f64) -> f64;
    #[link_name = "log2"]
    fn c_log2(x: f64) -> f64;
    #[link_name = "pow"]
    fn c_pow(x: f64, y: f64) -> f64;
    #[link_name = "lgamma"]
    fn c_lgamma(x: f64) -> f64;
    #[link_name = "frexp"]
    fn c_frexp(x: f64, e: *mut i32) -> f64;
    #[link_name = "ldexp"]
    fn c_ldexp(x: f64, e: i32) -> f64;
}

#[inline]
pub fn exp(x: f64) -> f64 {
    unsafe { c_exp(x) }
}
#[inline]
pub fn log(x: f64) -> f64 {
    unsafe { c_log(x) }
}
#[inline]
pub fn log1p(x: f64) -> f64 {
    unsafe { c_log1p(x) }
}
#[inline]
pub fn log2(x: f64) -> f64 {
    unsafe { c_log2(x) }
}
#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    unsafe { c_pow(x, y) }
}
/// glibc `lgamma` (used by R's `stirlerr`; note: *not* R's `lgammafn`).
#[inline]
pub fn lgamma(x: f64) -> f64 {
    unsafe { c_lgamma(x) }
}
#[inline]
pub fn frexp(x: f64) -> (f64, i32) {
    let mut e = 0i32;
    let r = unsafe { c_frexp(x, &mut e) };
    (r, e)
}
#[inline]
pub fn ldexp(x: f64, e: i32) -> f64 {
    unsafe { c_ldexp(x, e) }
}
/// IEEE sqrt is correctly rounded everywhere; Rust's is the hardware instruction.
#[inline]
pub fn sqrt(x: f64) -> f64 {
    x.sqrt()
}
