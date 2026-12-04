//! `R_strtod5(str, &end, '.', NA, exact = FALSE)` from R 4.6.2 (src/main/util.c:2143-2330).
//!
//! `read.delim()`/`scan()` parse numbers with this function. It accumulates
//! digits in `long double` and scales by powers of ten, which is *not*
//! correctly rounded. About 1 in 7,000 random decimal strings parse to a
//! different double than Rust's `str::parse::<f64>` gives. To get the
//! expression levels R would read from the same TSV, the parser is ported
//! exactly.

use super::ld::LD;
use super::mbcs::is_blank_string;

/// Parses a numeric field the way `read.delim(colClasses = "numeric")` does
/// (R 4.6.2 src/main/scan.c `fillBuffer` and `extractItem`):
///
/// * every space and tab in a numeric field is dropped, wherever it is
///   (`fillBuffer` "eat white space"), so `"1 000"` reads as 1000;
/// * an empty field, or one equal to an NA string (`NA`, plus `NaN` as the
///   reference harness passes it), is NA;
/// * otherwise `R_strtod(buf, &endp, NA = FALSE)` must leave only white space.
///
/// `isBlankString` decodes UTF-8 (see [`super::mbcs`]): white space such as U+3000 after
/// a number is allowed, and bytes that are not UTF-8 where R looks at them stop R.
///
/// Returns `None` where R stops (with "scan() expected 'a real'" or "invalid multibyte
/// string"), `Some(None)` for NA,
/// and `Some(Some(x))` for a number (which can be NaN, e.g. from "nan").
pub fn r_numeric_field(field: &[u8]) -> Option<Option<f64>> {
    let filtered: Vec<u8>;
    let buf: &[u8] = if field.iter().any(|&c| c == b' ' || c == b'\t') {
        filtered = field.iter().copied().filter(|&c| c != b' ' && c != b'\t').collect();
        &filtered
    } else {
        field
    };
    if buf.is_empty() || buf == b"NA" || buf == b"NaN" {
        return Some(None);
    }
    match r_strtod5(buf, false) {
        // R backed out: the value is NA_REAL and endp is the whole (blank or not) field
        (_, None) => is_blank_string(buf).ok()?.then_some(None),
        (v, Some(end)) => is_blank_string(&buf[end..]).ok()?.then_some(Some(v)),
    }
}

/// `R_strtod5(str, &endp, '.', NA, exact = FALSE)`: the value and the index `endp`
/// points to. When R "backs out" (`p = str`), the index is 0.
pub fn r_strtod(s: &[u8], na: bool) -> (f64, usize) {
    let (v, end) = r_strtod5(s, na);
    (v, end.unwrap_or(0))
}

/// C `isspace` for ASCII bytes (C and UTF-8 locales).
#[inline]
pub fn isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

fn starts_ci(s: &[u8], pat: &[u8]) -> bool {
    s.len() >= pat.len() && s[..pat.len()].eq_ignore_ascii_case(pat)
}

/// R's scale factor for `10^n` (0 <= n): `fac` after its square-and-multiply loop
/// (`for (n = expn, fac = 1; n; n >>= 1, p10 *= p10) if (n & 1) fac *= p10;`), in long double.
fn pow10_fac_uncached(n: i32) -> LD {
    let mut p10 = LD::from_f64(10.0);
    let mut fac = LD::from_f64(1.0);
    let mut n = n;
    while n != 0 {
        if n & 1 != 0 {
            fac = fac.mul(p10);
        }
        n >>= 1;
        p10 = p10.mul(p10);
    }
    fac
}

/// [`pow10_fac_uncached`], tabulated once for the exponents a field can reach
/// (|expn| <= 9999 + digits; larger values are computed directly). Same values.
fn pow10_fac(n: i32) -> LD {
    const N: usize = 400;
    static TABLE: std::sync::OnceLock<Vec<LD>> = std::sync::OnceLock::new();
    let t = TABLE.get_or_init(|| (0..N as i32).map(pow10_fac_uncached).collect());
    if (n as usize) < N {
        t[n as usize]
    } else {
        pow10_fac_uncached(n)
    }
}

/// Returns (value, Some(end index)) or (NA, None) when backed out (`p = str`).
fn r_strtod5(s: &[u8], na: bool) -> (f64, Option<usize>) {
    let dec = b'.';
    let at = |i: usize| -> u8 { if i < s.len() { s[i] } else { 0 } };
    let mut ans = LD::ZERO;
    let mut sign: f64 = 1.0;
    let mut p = 0usize;
    while isspace(at(p)) {
        p += 1;
    }
    if na && s[p..].starts_with(b"NA") {
        return (f64::NAN, Some(p + 2));
    }
    match at(p) {
        b'-' => {
            sign = -1.0;
            p += 1;
        }
        b'+' => p += 1,
        _ => {}
    }
    if starts_ci(&s[p..], b"NaN") {
        return (f64::NAN, Some(p + 3));
    } else if starts_ci(&s[p..], b"infinity") {
        return (sign * f64::INFINITY, Some(p + 8));
    } else if starts_ci(&s[p..], b"Inf") {
        return (sign * f64::INFINITY, Some(p + 3));
    }

    let ten = LD::from_f64(10.0);
    let mut expn: i32 = 0;
    if s.len() - p > 2 && at(p) == b'0' && (at(p + 1) == b'x' || at(p + 1) == b'X') {
        let sixteen = LD::from_f64(16.0);
        let mut exph: i32 = -1;
        p += 2;
        loop {
            let c = at(p);
            let d = match c {
                b'0'..=b'9' => (c - b'0') as i64,
                b'a'..=b'f' => (c - b'a' + 10) as i64,
                b'A'..=b'F' => (c - b'A' + 10) as i64,
                _ if c == dec => {
                    exph = 0;
                    p += 1;
                    continue;
                }
                _ => break,
            };
            ans = sixteen.mul(ans).add(LD::from_i64(d));
            if exph >= 0 {
                exph += 4;
            }
            p += 1;
        }
        if at(p) == b'p' || at(p) == b'P' {
            let mut expsign = 1;
            p += 1;
            match at(p) {
                b'-' => {
                    expsign = -1;
                    p += 1;
                }
                b'+' => p += 1,
                _ => {}
            }
            let mut ndig = 0;
            let mut n: i32 = 0;
            while at(p).is_ascii_digit() {
                n = if n < 9999 { n * 10 + (at(p) - b'0') as i32 } else { n };
                p += 1;
                ndig += 1;
            }
            if ndig == 0 {
                return (f64::NAN, None);
            }
            expn += expsign * n;
        }
        if ans.ne_zero() {
            let mut p2: f64 = 2.0;
            if exph > 0 {
                if expn - exph < -122 {
                    let mut fac = LD::from_f64(1.0);
                    let mut n = exph;
                    while n != 0 {
                        if n & 1 != 0 {
                            fac = fac.mul(LD::from_f64(p2));
                        }
                        n >>= 1;
                        p2 *= p2;
                    }
                    ans = ans.div(fac);
                    p2 = 2.0;
                } else {
                    expn -= exph;
                }
            }
            let mut fac = LD::from_f64(1.0);
            let mut n = expn.unsigned_abs();
            while n != 0 {
                if n & 1 != 0 {
                    fac = fac.mul(LD::from_f64(p2));
                }
                n >>= 1;
                p2 *= p2;
            }
            ans = if expn < 0 { ans.div(fac) } else { ans.mul(fac) };
        }
        return (sign * ans.to_f64(), Some(p));
    }

    // `ans = 10*ans + digit` in long double. While the value stays an integer below 2^63,
    // every such step is exact in x87's 64-bit significand, so it is accumulated in an
    // integer; from the first step that would exceed that, long double takes over from
    // exactly the same value.
    let mut acc: u64 = 0;
    let mut in_ld = false;
    let mut digit = |ans: &mut LD, d: u8| {
        if !in_ld {
            match acc.checked_mul(10).map(|v| v + d as u64) {
                Some(v) if v <= i64::MAX as u64 => {
                    acc = v;
                    return;
                }
                _ => {
                    *ans = LD::from_i64(acc as i64);
                    in_ld = true;
                }
            }
        }
        *ans = ten.mul(*ans).add(LD::from_i64(d as i64));
    };
    let mut ndigits: i32 = 0;
    while at(p).is_ascii_digit() {
        digit(&mut ans, at(p) - b'0');
        p += 1;
        ndigits += 1;
    }
    if at(p) == dec {
        p += 1;
        while at(p).is_ascii_digit() {
            digit(&mut ans, at(p) - b'0');
            p += 1;
            ndigits += 1;
            expn -= 1;
        }
    }
    if !in_ld {
        ans = LD::from_i64(acc as i64);
    }
    if ndigits == 0 {
        return (f64::NAN, None);
    }
    if at(p) == b'e' || at(p) == b'E' {
        let mut nd = 0;
        let mut expsign = 1;
        p += 1;
        match at(p) {
            b'-' => {
                expsign = -1;
                p += 1;
            }
            b'+' => p += 1,
            _ => {}
        }
        let mut n: i32 = 0;
        while at(p).is_ascii_digit() {
            n = if n < 9999 { n * 10 + (at(p) - b'0') as i32 } else { n };
            p += 1;
            nd += 1;
        }
        if nd == 0 {
            return (f64::NAN, None);
        }
        expn += expsign * n;
    }
    if expn + ndigits < -300 {
        for _ in 0..ndigits {
            ans = ans.div(LD::from_f64(10.0));
        }
        expn += ndigits;
    }
    let mut p10 = ten;
    let mut fac = LD::from_f64(1.0);
    if expn < -307 {
        let mut n = -expn;
        while n != 0 {
            if n & 1 != 0 {
                fac = fac.div(p10);
            }
            n >>= 1;
            p10 = p10.mul(p10);
        }
        ans = ans.mul(fac);
    } else if expn < 0 {
        ans = ans.div(pow10_fac(-expn));
    } else if ans.ne_zero() {
        ans = ans.mul(pow10_fac(expn));
    }
    if ans.gt_f64(f64::MAX) {
        return (sign * f64::INFINITY, Some(p));
    }
    (sign * ans.to_f64(), Some(p))
}
