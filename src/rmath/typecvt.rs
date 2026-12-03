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

use super::strtod::{is_blank, isspace, r_strtod};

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
/// empty, an NA string (`isNAstring(tmp, 1)`), or blank.
fn is_na_elt(s: &[u8]) -> bool {
    s.is_empty() || s == b"NA" || is_blank(s)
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
fn strtoc_end(s: &[u8], na: bool) -> usize {
    let (_, e1) = r_strtod(s, na);
    if is_blank(&s[e1..]) {
        return s.len();
    }
    if s[e1] == b'i' {
        // `if (endp == nptr)` the result is NA and endp stays at nptr
        return if e1 == 0 { 0 } else { e1 + 1 };
    }
    let (_, e2) = r_strtod(&s[e1..], na);
    let e2 = e1 + e2;
    if e2 < s.len() && s[e2] == b'i' { e2 + 1 } else { 0 }
}

fn real_ok(s: &[u8], na: bool) -> bool {
    let (_, e) = r_strtod(s, na);
    is_blank(&s[e..])
}

fn complex_ok(s: &[u8], na: bool) -> bool {
    let e = strtoc_end(s, na);
    is_blank(&s[e..])
}

fn ruleout_types(s: &[u8], t: &mut Info) {
    if t.logical {
        if is_logical_token(s) {
            t.integer = false;
            t.real = false;
            t.complex = false;
            return;
        }
        t.logical = false;
    }
    if t.integer && strtoi_is_na(s) {
        t.integer = false;
    }
    if t.real && !real_ok(s, true) {
        t.real = false;
    }
    if t.complex && !complex_ok(s, true) {
        t.complex = false;
    }
}

/// The type `type.convert(x, as.is = TRUE)` returns for a character vector without NA_character_.
pub fn type_convert(x: &[&[u8]]) -> RType {
    let mut t = Info {
        logical: true,
        integer: true,
        real: true,
        complex: true,
    };
    if let Some(s) = x.iter().find(|s| !is_na_elt(s)) {
        ruleout_types(s, &mut t);
    }
    if t.logical {
        for s in x.iter().filter(|s| !is_na_elt(s)) {
            if !is_logical_token(s) {
                t.logical = false;
                ruleout_types(s, &mut t);
                break;
            }
        }
        if t.logical {
            return RType::Logical;
        }
    }
    if t.integer {
        for s in x.iter().filter(|s| !is_na_elt(s)) {
            if strtoi_is_na(s) {
                t.integer = false;
                ruleout_types(s, &mut t);
                break;
            }
        }
        if t.integer {
            return RType::Integer;
        }
    }
    if t.real {
        for s in x.iter().filter(|s| !is_na_elt(s)) {
            if !real_ok(s, false) {
                t.real = false;
                ruleout_types(s, &mut t);
                break;
            }
        }
        if t.real {
            return RType::Double;
        }
    }
    if t.complex {
        for s in x.iter().filter(|s| !is_na_elt(s)) {
            if !complex_ok(s, false) {
                t.complex = false;
                ruleout_types(s, &mut t);
                break;
            }
        }
        if t.complex {
            return RType::Complex;
        }
    }
    RType::Character
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tc(v: &[&str]) -> RType {
        let b: Vec<&[u8]> = v.iter().map(|s| s.as_bytes()).collect();
        type_convert(&b)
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
