//! The column type `read.delim()` gives a character column, from R 4.6.2
//! `type.convert()` (src/library/utils/src/io.c: `typeconvert`, `ruleout_types`,
//! `strtoc`, `Strtoi`), with the defaults `read.delim()` uses:
//! `na.strings = "NA"`, `tryLogical = TRUE`, `numerals = "allow.loss"`.
//!
//! Rsubread's `scanFasta()` reads its `.faSummary` table with `read.delim()`.
//! If the transcript names do not stay character, `simReads()` passes a
//! non-character vector to C as `char **`, which is undefined behaviour.
//! `simreads` refuses such inputs, so it must know exactly when R would convert
//! the column. The order of the passes matters (the screening passes use
//! `R_strtod(NA = TRUE)`, the converting passes `NA = FALSE`), so the
//! algorithm is ported literally rather than summarised.

use super::mbcs::{InvalidMultibyte, is_blank_string};
use super::strtod::{isspace, r_strtod};

type R<T> = Result<T, InvalidMultibyte>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RType {
    Logical,
    Integer,
    Double,
    Complex,
    Character,
}

struct Info {
    logical: bool,
    integer: bool,
    real: bool,
    complex: bool,
}

/// The NA test `typeconvert` applies before converting an element:
/// empty, an NA string (`isNAstring(tmp, 1)`), or blank. `isBlankString` can stop R.
fn is_na_elt(s: &[u8]) -> R<bool> {
    Ok(s.is_empty() || s == b"NA" || is_blank_string(s)?)
}

fn is_logical_token(s: &[u8]) -> bool {
    matches!(s, b"F" | b"T" | b"FALSE" | b"TRUE")
}

/// `Strtoi(s, 10)` (io.c): `strtol` in base 10, NA unless the whole string is consumed
/// and the value fits in an int other than `INT_MIN` (`NA_INTEGER`).
fn strtoi_is_na(s: &[u8]) -> bool {
    let mut p = 0;
    while p < s.len() && isspace(s[p]) {
        p += 1;
    }
    let mut neg = false;
    if p < s.len() && (s[p] == b'+' || s[p] == b'-') {
        neg = s[p] == b'-';
        p += 1;
    }
    let d0 = p;
    let mut v: i128 = 0;
    while p < s.len() && s[p].is_ascii_digit() {
        if v < (1i128 << 80) {
            v = v * 10 + (s[p] - b'0') as i128;
        }
        p += 1;
    }
    if p == d0 {
        // no digits: endp = nptr, which is not "" here
        return true;
    }
    if p != s.len() {
        return true;
    }
    let v = if neg { -v } else { v };
    // strtol overflow (ERANGE) or outside int, or == NA_INTEGER
    v > i32::MAX as i128 || v <= i32::MIN as i128
}

/// `strtoc(s, &endp, NA, ...)` from io.c; returns the end index.
fn strtoc_end(s: &[u8], na: bool) -> R<usize> {
    let (_, e1) = r_strtod(s, na);
    if is_blank_string(&s[e1..])? {
        return Ok(s.len());
    }
    if s[e1] == b'i' {
        // `if (endp == nptr)` the result is NA and endp stays at nptr
        return Ok(if e1 == 0 { 0 } else { e1 + 1 });
    }
    let (_, e2) = r_strtod(&s[e1..], na);
    let e2 = e1 + e2;
    Ok(if e2 < s.len() && s[e2] == b'i' { e2 + 1 } else { 0 })
}

fn real_ok(s: &[u8], na: bool) -> R<bool> {
    let (_, e) = r_strtod(s, na);
    is_blank_string(&s[e..])
}

fn complex_ok(s: &[u8], na: bool) -> R<bool> {
    let e = strtoc_end(s, na)?;
    is_blank_string(&s[e..])
}

fn ruleout_types(s: &[u8], t: &mut Info) -> R<()> {
    if t.logical {
        if is_logical_token(s) {
            t.integer = false;
            t.real = false;
            t.complex = false;
            return Ok(());
        }
        t.logical = false;
    }
    if t.integer && strtoi_is_na(s) {
        t.integer = false;
    }
    if t.real && !real_ok(s, true)? {
        t.real = false;
    }
    if t.complex && !complex_ok(s, true)? {
        t.complex = false;
    }
    Ok(())
}

/// Whether element `s` of a column `type.convert()` gave type `ty` (not character) is NA,
/// or not finite for a double or complex column: what `.C()` refuses ("NAs in foreign
/// function call" for logical and integer, "NA/NaN/Inf ..." for double and complex).
pub fn converted_not_finite(s: &[u8], ty: RType) -> bool {
    if is_na_elt(s).unwrap_or(true) {
        return true;
    }
    match ty {
        RType::Double => !r_strtod(s, true).0.is_finite(),
        RType::Complex => {
            let (v1, e1) = r_strtod(s, true);
            if is_blank_string(&s[e1..]).unwrap_or(false) {
                return !v1.is_finite();
            }
            if s[e1] == b'i' {
                return !v1.is_finite();
            }
            let (v2, _) = r_strtod(&s[e1..], true);
            !v1.is_finite() || !v2.is_finite()
        }
        _ => false,
    }
}

/// The type `type.convert(x, as.is = TRUE)` returns for a character vector without
/// NA_character_, or the error R stops with: in a UTF-8 locale `isBlankString` decodes
/// the strings it looks at, and bytes that are not UTF-8 stop R with "invalid
/// multibyte string". Which strings R looks at depends on the order of the passes.
pub fn type_convert(x: &[&[u8]]) -> Result<RType, InvalidMultibyte> {
    let mut t = Info {
        logical: true,
        integer: true,
        real: true,
        complex: true,
    };
    // the first element that is not NA screens out types
    for s in x {
        if !is_na_elt(s)? {
            ruleout_types(s, &mut t)?;
            break;
        }
    }
    // each pass converts element by element, until one element does not fit
    type Flag = fn(&mut Info) -> &mut bool;
    type Fits = fn(&[u8]) -> R<bool>;
    let passes: [(Flag, Fits, RType); 4] = [
        (|t| &mut t.logical, |s| Ok(is_logical_token(s)), RType::Logical),
        (|t| &mut t.integer, |s| Ok(!strtoi_is_na(s)), RType::Integer),
        (|t| &mut t.real, |s| real_ok(s, false), RType::Double),
        (|t| &mut t.complex, |s| complex_ok(s, false), RType::Complex),
    ];
    for (flag, fits, ty) in passes {
        if !*flag(&mut t) {
            continue;
        }
        for s in x {
            if !is_na_elt(s)? && !fits(s)? {
                *flag(&mut t) = false;
                ruleout_types(s, &mut t)?;
                break;
            }
        }
        if *flag(&mut t) {
            return Ok(ty);
        }
    }
    Ok(RType::Character)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tc(v: &[&str]) -> RType {
        let b: Vec<&[u8]> = v.iter().map(|s| s.as_bytes()).collect();
        type_convert(&b).unwrap()
    }

    /// Checked in R 4.6.2 (en_US.UTF-8): which byte strings stop `type.convert()`.
    #[test]
    fn multibyte_matches_r() {
        use RType::*;
        let ok: &[(&[&[u8]], RType)] = &[
            (&[b"tx1", b"tx\xe9"], Character),
            (&[b"tx1", b"\xe9tx"], Character),
            (&[b"NA", b"tx2"], Character),
            (&[b"tx1", b"NA", b"tx3"], Character),
            (&[b"1\xe3\x80\x80", b"2"], Double),
            (&[b"\xe3\x80\x80", b"1"], Integer),
            (&[b"\xc2\xa0", b"1"], Character),
            (&[b"tx1", b"\xe3\x80\x80"], Character),
        ];
        for (x, want) in ok {
            assert_eq!(type_convert(x), Ok(*want), "{x:x?}");
        }
        let err: &[(&[&[u8]], &str)] = &[
            (&[b"\xe9tx", b"tx1"], "<e9>tx"),
            (&[b"1", b"\xe9"], "<e9>"),
            (&[b"1\xe9", b"2"], "<e9>"),
            (&[b" \xe9", b"2"], "<e9>"),
        ];
        for (x, at) in err {
            let e = type_convert(x).unwrap_err();
            assert_eq!(e.to_string(), format!("invalid multibyte string at '{at}'"), "{x:x?}");
        }
    }

    /// Expected classes checked in R 4.6.2 with `read.delim()` / `type.convert(as.is = TRUE)`.
    #[test]
    fn matches_r() {
        use RType::*;
        let cases: &[(&[&str], RType)] = &[
            (&["TRUE", "1"], Character),
            (&["true", "false"], Character),
            (&["F", "true"], Character),
            (&["True", "F"], Character),
            (&["1+2i", "T"], Character),
            (&["0x1p3", "1"], Double),
            (&["0x1.8", "1"], Double),
            (&[" ", "1"], Integer),
            (&["T", "F"], Logical),
            (&["TRUE", "FALSE"], Logical),
            (&["1", "2.5"], Double),
            (&["1e5", "Inf"], Double),
            (&["NaN", "1"], Double),
            (&["-inf", "2"], Double),
            (&["1i", "2"], Complex),
            (&["1L", "2"], Character),
            (&["  3 ", "4"], Double),
            (&[" T", "F"], Character),
            (&["0x10", "5"], Double),
            (&[".5", "5."], Double),
            (&["1d5", "2"], Character),
            (&["+3", "-0"], Integer),
            (&["1,5", "2"], Character),
            (&["NA", "1"], Integer),
            (&[" ", " "], Logical),
            (&["TRUE"], Logical),
            (&["tRUE", "T"], Character),
            (&["1+2j", "3"], Character),
            (&["1e", "2"], Character),
            (&["0x", "1"], Character),
            (&["Infinity", "1"], Double),
            (&["nan", "1"], Double),
            (&["1 2", "3"], Character),
            (&["2i", "3+i"], Character),
            (&["i", "1"], Character),
            (&[" i", "2"], Character),
            (&["NA  ", "1"], Character),
            (&["-2147483648", "1"], Double),
            (&["2147483647", "1"], Integer),
            (&["1+i", "2"], Character),
            (&["1e5i", "2"], Complex),
            (&["NAi", "2"], Character),
            (&["\x0b3", "4"], Integer),
            (&["3\x0b", "4"], Double),
            (&["Inf", "TRUE"], Character),
            (&["1-2i", "3"], Complex),
            (&["0x1p3i", "1"], Complex),
            (&["tx1", "tx2"], Character),
            (&["ENST00000456328.2", "ENST00000450305.2"], Character),
        ];
        for (x, want) in cases {
            assert_eq!(tc(x), *want, "{x:?}");
        }
    }
}
