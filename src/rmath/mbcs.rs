//! R's `isBlankString()` in a UTF-8 locale (R 4.6.2 src/main/util.c), with glibc's
//! `mbrtowc()` and `iswspace()` as R calls them on x86_64 Linux.
//!
//! `read.delim()` (through `type.convert()` and `scan()`) asks whether a field is blank,
//! and whether the text after a number is blank, with `isBlankString`. In a multibyte
//! locale that function decodes the string character by character with `Mbrtowc`, which
//! stops R with "invalid multibyte string at '...'" at the first byte sequence glibc
//! cannot decode, and tests each character with `iswspace`. So bytes that are not UTF-8
//! make R stop, but only when R looks at them; and Unicode spaces such as U+3000 are
//! blank. Both were checked against R 4.6.2 (see `ref_rmath.R`, `mbblank.txt`).

/// glibc's UTF-8 `mbrtowc` on the start of `s`: the code point and the number of bytes
/// it takes, or None for an invalid or incomplete sequence (`(size_t)-1` or `-2`).
///
/// glibc decodes the original UTF-8 forms of up to six bytes (code points up to
/// 0x7FFFFFFF), and rejects overlong forms, UTF-16 surrogates, 0xFE and 0xFF, stray
/// continuation bytes and sequences cut short.
pub fn mbrtowc(s: &[u8]) -> Option<(u32, usize)> {
    let b0 = *s.first()?;
    let (len, init, min) = match b0 {
        0x00..=0x7f => return Some((b0 as u32, 1)),
        0xc2..=0xdf => (2, (b0 & 0x1f) as u32, 0x80),
        0xe0..=0xef => (3, (b0 & 0x0f) as u32, 0x800),
        0xf0..=0xf7 => (4, (b0 & 0x07) as u32, 0x1_0000),
        0xf8..=0xfb => (5, (b0 & 0x03) as u32, 0x20_0000),
        0xfc..=0xfd => (6, (b0 & 0x01) as u32, 0x400_0000),
        _ => return None, // continuation byte, 0xc0/0xc1 (always overlong), 0xfe, 0xff
    };
    if s.len() < len {
        return None;
    }
    let mut cp = init;
    for &c in &s[1..len] {
        if c & 0xc0 != 0x80 {
            return None;
        }
        cp = (cp << 6) | (c & 0x3f) as u32;
    }
    if cp < min || (0xd800..=0xdfff).contains(&cp) {
        return None;
    }
    Some((cp, len))
}

/// glibc `iswspace` in UTF-8 locales (C.UTF-8 and en_US.UTF-8 agree).
pub fn iswspace(cp: u32) -> bool {
    matches!(cp, 0x09..=0x0d | 0x20 | 0x1680 | 0x2000..=0x2006 | 0x2008..=0x200a | 0x2028 | 0x2029 | 0x205f | 0x3000)
}

/// glibc's `mbrtowc(NULL, s, n, ps)` with a conversion state, as R's error formatter
/// calls it: decodes at most `n` bytes of `s` (followed by its NUL terminator).
/// A character that does not fit in `n` bytes but is valid so far is kept in the state
/// (`-2`); the next call completes it from the following bytes. An invalid sequence
/// (`-1`) leaves the state as it was.
#[derive(Default)]
struct MbState {
    /// bytes of a character begun by an earlier call, and its total length
    partial: Vec<u8>,
    len: usize,
}

enum Mb {
    /// a whole character: the number of bytes taken from this call's input
    Char(usize),
    /// `(size_t)-2`: incomplete
    Incomplete,
    /// `(size_t)-1`: invalid
    Invalid,
}

fn seq_len(b0: u8) -> Option<usize> {
    match b0 {
        0x00..=0x7f => Some(1),
        0xc2..=0xdf => Some(2),
        0xe0..=0xef => Some(3),
        0xf0..=0xf7 => Some(4),
        0xf8..=0xfb => Some(5),
        0xfc..=0xfd => Some(6),
        _ => None,
    }
}

fn mbrtowc_state(s: &[u8], n: usize, st: &mut MbState) -> Mb {
    if n == 0 {
        return Mb::Incomplete;
    }
    // the bytes seen so far, then this call's input (the string ends with a NUL)
    let mut buf = st.partial.clone();
    let len = if buf.is_empty() {
        match s.first().and_then(|&b| seq_len(b)) {
            Some(l) => l,
            None => return Mb::Invalid,
        }
    } else {
        st.len
    };
    let have = buf.len();
    let mut taken = 0;
    while buf.len() < len && taken < n {
        let c = s.get(taken).copied().unwrap_or(0);
        if !buf.is_empty() && c & 0xc0 != 0x80 {
            return Mb::Invalid;
        }
        buf.push(c);
        taken += 1;
    }
    if buf.len() < len {
        st.partial = buf;
        st.len = len;
        return Mb::Incomplete;
    }
    match mbrtowc(&buf) {
        Some((_, l)) if l == len => {
            st.partial.clear();
            Mb::Char(len - have)
        }
        _ => Mb::Invalid,
    }
}

/// Where `Mbrtowc` stopped R: the rest of the string from the offending position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InvalidMultibyte(pub Vec<u8>);

impl InvalidMultibyte {
    /// R's message, as bytes (R 4.6.2 src/main/util.c `Mbrtowc`): valid characters as
    /// they are, every other byte as `<xx>`. R decodes the rest with
    /// `mbrtowc(NULL, p, n, ps)`, where `n` starts at `MB_CUR_MAX` (6) and loses every
    /// byte written; once `n` reaches 0, the next byte is shown as `<xx>` and `n` wraps
    /// around to `SIZE_MAX`. The state `ps` carries over between calls.
    pub fn r_message(&self) -> Vec<u8> {
        let s = &self.0;
        let mut out = b"invalid multibyte string at '".to_vec();
        let mut st = MbState::default();
        let mut n: usize = 6;
        let mut p = 0;
        let mut first = true;
        while p < s.len() && s[p] != 0 {
            // R does not call mbrtowc again for the first byte: that call already failed
            let r = if first {
                Mb::Invalid
            } else {
                mbrtowc_state(&s[p..], n, &mut st)
            };
            first = false;
            match r {
                Mb::Char(used) => {
                    out.extend_from_slice(&s[p..p + used]);
                    p += used;
                    n -= used;
                }
                Mb::Incomplete | Mb::Invalid => {
                    out.extend_from_slice(format!("<{:02x}>", s[p]).as_bytes());
                    p += 1;
                    n = n.wrapping_sub(1);
                }
            }
        }
        out.push(b'\'');
        out
    }
}

impl std::fmt::Display for InvalidMultibyte {
    /// R's message; bytes that are not UTF-8 (glibc accepts more than Rust) are shown as
    /// U+FFFD here: print [`InvalidMultibyte::r_message`] for R's exact bytes.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.r_message()))
    }
}

impl std::error::Error for InvalidMultibyte {}

/// R's `isBlankString(s)` in a UTF-8 locale: true if every character is white space.
/// It decodes only as far as the first character that is not white space, so invalid
/// bytes after that do not matter.
pub fn is_blank_string(s: &[u8]) -> Result<bool, InvalidMultibyte> {
    let mut p = 0;
    while p < s.len() {
        if s[p] == 0 {
            break; // `Mbrtowc` returns 0 at the terminating NUL
        }
        match mbrtowc(&s[p..]) {
            Some((cp, n)) => {
                if !iswspace(cp) {
                    return Ok(false);
                }
                p += n;
            }
            None => return Err(InvalidMultibyte(s[p..].to_vec())),
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Outcomes checked in R 4.6.2 on glibc 2.39 with `type.convert(c(x, "1"))`.
    #[test]
    fn decoder_matches_glibc() {
        let ok = |h: &[u8]| mbrtowc(h).is_some_and(|(_, n)| n == h.len());
        for h in [
            &b"\xf4\x8f\xbf\xbf"[..],
            b"\xf4\x90\x80\x80",
            b"\xf5\x80\x80\x80",
            b"\xf7\xbf\xbf\xbf",
            b"\xf8\x88\x80\x80\x80",
            b"\xfb\xbf\xbf\xbf\xbf",
            b"\xfc\x84\x80\x80\x80\x80",
            b"\xfd\xbf\xbf\xbf\xbf\xbf",
            b"\xc2\x80",
            b"\xe0\xa0\x80",
            b"\xed\x9f\xbf",
            b"\xee\x80\x80",
            b"\xef\xbf\xbf",
            b"\xf0\x90\x80\x80",
        ] {
            assert!(ok(h), "{h:x?} should decode");
        }
        for h in [
            &b"\xfe"[..],
            b"\xff",
            b"\xc0\x80",
            b"\xc1\xbf",
            b"\xe0\x80\x80",
            b"\xed\xa0\x80",
            b"\xf0\x80\x80\x80",
            b"\xe4\xb8",
            b"\xe4",
            b"\x80",
            b"\xbf",
            b"\xc2",
            b"\xc2A",
            b"\xe1\x80A",
            b"\xf0\x90\x80",
        ] {
            assert!(mbrtowc(h).is_none(), "{h:x?} should not decode");
        }
        assert_eq!(is_blank_string(b"\xe3\x80\x80"), Ok(true));
        assert_eq!(is_blank_string(b"\xe1\x9a\x80 \t"), Ok(true));
        assert!(is_blank_string(b"\xe3\x80\x80\xe9").is_err());
        assert!(is_blank_string(b" \xe9").is_err());
        assert_eq!(is_blank_string(b"x\xe9"), Ok(false));
        assert_eq!(is_blank_string(b"\xc2\xa0"), Ok(false));
        assert_eq!(
            is_blank_string(b"\xe9 x").unwrap_err().to_string(),
            "invalid multibyte string at '<e9> x'"
        );
    }

    /// R 4.6.2's messages for `type.convert(c(x, "a"))` (glibc 2.39): the byte budget,
    /// characters cut by it and completed by the next call, a state stuck on a partial
    /// character, and bytes glibc accepts but Rust's UTF-8 does not.
    #[test]
    fn message_matches_r() {
        let cases: &[(&[u8], &[u8])] = &[
            (b"\xe9abcdefgh", b"<e9>abcde<66>gh"),
            (b"\xe9abc\xe4\xb8\xadxy", b"<e9>abc<e4>\xb8<ad>xy"),
            (b"\xe9abcd\xe4\xb8\xadxy", b"<e9>abcd<e4><b8><ad><78><79>"),
            (b"\xe9abcde\xe4\xb8\xadxy", b"<e9>abcde<e4><b8><ad>xy"),
            (b"\xe9a\xe4\xb8\xadxyzw", b"<e9>a\xe4\xb8\xadx<79>zw"),
            (b"\xe9ab\xf0\x9f\x98\x80x", b"<e9>ab<f0>\x9f<98><80>x"),
            (b"\xe9abc\xe4\xb8xy", b"<e9>abc<e4>\xb8<78>y"),
            (b"\xe9abc\xe4Axy", b"<e9>abc<e4>A<78>y"),
            (b"\xe9\xf4\x90\x80\x80A", b"<e9>\xf4\x90\x80\x80A"),
            (
                b"\xe9\xe9\xe9\xe9\xe9\xe9\xe9\xe9A",
                b"<e9><e9><e9><e9><e9><e9><e9><e9><41>",
            ),
            (b"\xe4\xb8AB", b"<e4><b8>AB"),
            (b"\xe9abcd\xc2\xa0x", b"<e9>abcd<c2><a0><78>"),
            (b"\xe9abcd\xc2Ax", b"<e9>abcd<c2><41><78>"),
        ];
        for (x, want) in cases {
            let mut w = b"invalid multibyte string at '".to_vec();
            w.extend_from_slice(want);
            w.push(b'\'');
            let e = is_blank_string(x).unwrap_err();
            assert_eq!(e.r_message(), w, "{x:x?}: {}", String::from_utf8_lossy(&e.r_message()));
        }
    }
}
