//! Differential tests of the R 4.6.2 ports against values produced by R itself.
//! Reference data: `Rscript tests/validation/ref_rmath.R tests/data/rmath`
//! (generated, not committed). Every comparison is exact: bit-for-bit
//! doubles and identical integers.

use simreads::rmath::dgamma::dgamma_log;
use simreads::rmath::dist::{Sampler, rbinom, rmultinom, runif01};
use simreads::rmath::rng::RRng;
use simreads::rmath::vec::{r_cumsum, r_mean, r_sum};
use std::path::PathBuf;

fn data(name: &str) -> String {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/rmath")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|_| {
        panic!(
            "missing {}: run `Rscript tests/validation/ref_rmath.R tests/data/rmath` first",
            p.display()
        )
    })
}

fn f(s: &str) -> f64 {
    s.parse::<f64>().unwrap_or_else(|_| match s {
        "Inf" => f64::INFINITY,
        "-Inf" => f64::NEG_INFINITY,
        "NaN" | "NA" => f64::NAN,
        _ => panic!("bad float {s}"),
    })
}

fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
}

/// Splits "key v v v key2 v v" style tokens into the values following `key` up to the next alphabetic key.
fn section<'a>(toks: &'a [&'a str], key: &str) -> &'a [&'a str] {
    let i = toks
        .iter()
        .position(|t| *t == key)
        .unwrap_or_else(|| panic!("no key {key}"))
        + 1;
    let mut j = i;
    while j < toks.len() && !is_key(toks[j]) {
        j += 1;
    }
    &toks[i..j]
}
fn is_key(t: &str) -> bool {
    t.chars().next().is_some_and(|c| c.is_ascii_alphabetic()) && !matches!(t, "Inf" | "NaN" | "NA")
}

#[test]
fn set_seed_and_runif() {
    let d = data("unif.txt");
    let lines: Vec<&str> = d.lines().collect();
    let mut checked = 0;
    for pair in lines.chunks(2) {
        let t0: Vec<&str> = pair[0].split(' ').collect();
        let seed: i32 = t0[1].parse().unwrap();
        let state: Vec<i64> = section(&t0, "state").iter().map(|s| s.parse().unwrap()).collect();
        let mut rng = RRng::set_seed(seed);
        let mine: Vec<i64> = rng.state().iter().map(|&u| u as i32 as i64).collect();
        assert_eq!(mine, state, "set.seed({seed}) state");
        let t1: Vec<&str> = pair[1].split(' ').collect();
        for (k, s) in section(&t1, "runif").iter().enumerate() {
            let r = runif01(&mut rng);
            assert!(same(r, f(s)), "seed {seed} draw {k}: {r} vs {s}");
            checked += 1;
        }
    }
    assert!(checked >= 20000);
}

#[test]
fn rbinom_matches() {
    let d = data("rbinom.txt");
    let mut n_cases = 0;
    for line in d.lines() {
        let t: Vec<&str> = line.split(' ').collect();
        let seed: i32 = t[1].parse().unwrap();
        let (n, p) = (f(t[2]), f(t[3]));
        let mut rng = RRng::set_seed(seed);
        for (k, s) in section(&t, "x").iter().enumerate() {
            let x = rbinom(&mut rng, n, p);
            assert_eq!(x, f(s), "rbinom(n={n}, p={p}) draw {k}");
        }
        let nx = section(&t, "next")[0];
        assert!(
            same(runif01(&mut rng), f(nx)),
            "stream position after rbinom(n={n}, p={p})"
        );
        n_cases += 1;
    }
    assert!(n_cases > 100);
}

#[test]
fn rmultinom_matches() {
    let d = data("rmultinom.txt");
    let lines: Vec<&str> = d.lines().collect();
    let mut n_cases = 0;
    for pair in lines.chunks(2) {
        let t0: Vec<&str> = pair[0].split(' ').collect();
        let seed: i32 = t0[1].parse().unwrap();
        let size: i32 = t0[2].parse().unwrap();
        let prob: Vec<f64> = section(&t0, "prob").iter().map(|s| f(s)).collect();
        let t1: Vec<&str> = pair[1].split(' ').collect();
        let want: Vec<i32> = section(&t1, "x").iter().map(|s| s.parse().unwrap()).collect();
        let mut rng = RRng::set_seed(seed);
        let got = rmultinom(&mut rng, size, &prob).unwrap();
        assert_eq!(got, want, "rmultinom K={} size={size}", prob.len());
        assert!(
            same(runif01(&mut rng), f(section(&t1, "next")[0])),
            "stream position K={} size={size}",
            prob.len()
        );
        n_cases += 1;
    }
    assert!(n_cases >= 30);
}

#[test]
fn sample_int_matches() {
    let d = data("sample.txt");
    let lines: Vec<&str> = d.lines().collect();
    let mut kinds = (0, 0);
    for pair in lines.chunks(2) {
        let t0: Vec<&str> = pair[0].split(' ').collect();
        let seed: i32 = t0[1].parse().unwrap();
        let prob: Vec<f64> = section(&t0, "prob").iter().map(|s| f(s)).collect();
        let t1: Vec<&str> = pair[1].split(' ').collect();
        let want: Vec<i32> = section(&t1, "x").iter().map(|s| s.parse().unwrap()).collect();
        let sampler = Sampler::new(&prob).unwrap();
        match sampler {
            Sampler::Walker { .. } => kinds.0 += 1,
            Sampler::Inversion { .. } => kinds.1 += 1,
        }
        let mut rng = RRng::set_seed(seed);
        let got: Vec<i32> = (0..want.len()).map(|_| sampler.draw(&mut rng)).collect();
        assert_eq!(got, want, "sample.int n={} ({})", prob.len(), t0[3]);
        assert!(
            same(runif01(&mut rng), f(section(&t1, "next")[0])),
            "stream position n={}",
            prob.len()
        );
    }
    assert!(kinds.0 > 5 && kinds.1 > 5, "both sampler kinds exercised: {kinds:?}");
}

#[test]
fn dgamma_log_matches() {
    let d = data("dgamma.txt");
    let mut x: Vec<f64> = (1..=2000).map(|v| v as f64).collect();
    x.extend([0.5, 1e-300, 1e5, 1e8]);
    let mut n = 0;
    for line in d.lines() {
        let t: Vec<&str> = line.split(' ').collect();
        let (alpha, beta) = (f(t[3]), f(t[4]));
        // the shape/scale derivation itself: (mean/sd)^2 is x*x in R
        let (mean, sd) = (f(t[1]), f(t[2]));
        let a2 = (mean / sd) * (mean / sd);
        assert!(same(a2, alpha), "alpha for mean={mean} sd={sd}");
        assert!(same(mean / a2, beta), "beta for mean={mean} sd={sd}");
        for (xi, s) in x.iter().zip(section(&t, "y")) {
            let y = dgamma_log(*xi, alpha, beta).unwrap();
            assert!(same(y, f(s)), "dgamma({xi}, {alpha}, {beta}) = {y:e} vs R {s}");
            n += 1;
        }
    }
    assert!(n > 100000);
}

#[test]
fn long_double_reductions_match() {
    let d = data("vec.txt");
    let lines: Vec<&str> = d.lines().collect();
    for pair in lines.chunks(2) {
        let v: Vec<f64> = pair[0].split(' ').skip(1).map(f).collect();
        let t: Vec<&str> = pair[1].split(' ').collect();
        assert!(same(r_sum(&v), f(section(&t, "sum")[0])), "sum");
        assert!(same(r_mean(&v), f(section(&t, "mean")[0])), "mean");
        let cs = r_cumsum(&v);
        for (a, b) in cs.iter().zip(section(&t, "cumsum")) {
            assert!(same(*a, f(b)), "cumsum");
        }
    }
}

#[test]
fn r_strtod_matches_read_delim() {
    use simreads::rmath::strtod::r_numeric_field;
    let inp = data("strtod_in.txt");
    let out = data("strtod_out.txt");
    let mut n = 0;
    for (s, want) in inp.lines().zip(out.lines()) {
        // this reference uses na.strings = character(0); NA and NaN both compare as NaN here
        let got = r_numeric_field(s.as_bytes())
            .unwrap_or_else(|| panic!("not numeric: {s:?}"))
            .unwrap_or(f64::NAN);
        assert!(same(got, f(want)), "R_strtod({s:?}) = {got:e} but R read {want}");
        n += 1;
    }
    assert!(n > 250000, "{n}");
}

/// Checks `type_convert` on a file of `class<TAB>nbytes...<TAB>strings...` lines written by
/// `ref_rmath.R`; a class `ERR:<message>` is an error R stopped with.
fn check_type_convert(file: &str, min: usize) {
    use simreads::rmath::typecvt::{RType, type_convert};
    let d = std::fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/rmath")
            .join(file),
    )
    .expect("run ref_rmath.R first");
    let (mut n, mut errs) = (0, 0);
    for line in d.split(|&b| b == b'\n').filter(|l| !l.is_empty()) {
        let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        let k = (f.len() - 1) / 2;
        let x: Vec<&[u8]> = f[1 + k..].to_vec();
        for (j, s) in x.iter().enumerate() {
            assert_eq!(
                std::str::from_utf8(f[1 + j]).unwrap().parse::<usize>().unwrap(),
                s.len()
            );
        }
        let strs: Vec<String> = x.iter().map(|s| String::from_utf8_lossy(s).into_owned()).collect();
        let got = type_convert(&x);
        if let Some(msg) = f[0].strip_prefix(b"ERR:") {
            match got {
                Err(e) => assert_eq!(
                    e.r_message(),
                    msg,
                    "type.convert({strs:?}): R {:?}, simreads {:?}",
                    String::from_utf8_lossy(msg),
                    e.to_string()
                ),
                Ok(t) => panic!(
                    "type.convert({strs:?}): R stops with {:?}, simreads gives {t:?}",
                    String::from_utf8_lossy(msg)
                ),
            }
            errs += 1;
        } else {
            let want = match f[0] {
                b"logical" => RType::Logical,
                b"integer" => RType::Integer,
                b"numeric" => RType::Double,
                b"complex" => RType::Complex,
                b"character" => RType::Character,
                o => panic!("class {}", String::from_utf8_lossy(o)),
            };
            assert_eq!(got, Ok(want), "type.convert({strs:?})");
        }
        n += 1;
    }
    assert!(n >= min, "{file}: {n} cases");
    eprintln!("{file}: {n} cases, {errs} where R stops");
}

#[test]
fn type_convert_matches_r() {
    check_type_convert("typecvt.txt", 20000);
}

/// Bytes that are not UTF-8 and Unicode white space (R's `isBlankString` with `mbrtowc`).
#[test]
fn type_convert_multibyte_matches_r() {
    check_type_convert("typecvt_mb.txt", 20000);
}

/// Longer strings: R's error message and its byte budget (`InvalidMultibyte::r_message`).
#[test]
fn type_convert_multibyte_message_matches_r() {
    check_type_convert("typecvt_mbmsg.txt", 20000);
}

/// Checks `r_numeric_field` on `value<TAB>field` lines from `ref_rmath.R`.
fn check_numeric_field(file: &str, min: usize) {
    use simreads::rmath::strtod::r_numeric_field;
    let d = std::fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/rmath")
            .join(file),
    )
    .expect("run ref_rmath.R first");
    let mut n = 0;
    for line in d.split(|&b| b == b'\n').filter(|l| !l.is_empty()) {
        let tab = line.iter().position(|&b| b == b'\t').unwrap();
        let (want, field) = (std::str::from_utf8(&line[..tab]).unwrap(), &line[tab + 1..]);
        let got = r_numeric_field(field);
        let shown = String::from_utf8_lossy(field);
        match want {
            "ERR" => assert!(got.is_none(), "{shown:?}: R errors, got {got:?}"),
            "NA" => assert_eq!(got, Some(None), "{shown:?}: R gives NA"),
            v => {
                let g = got
                    .unwrap_or_else(|| panic!("{shown:?}: R gives {v}, simreads errors"))
                    .expect("not NA");
                assert!(same(g, f(v)), "{shown:?}: R gives {v}, simreads {g:e}");
            }
        }
        n += 1;
    }
    assert!(n > min, "{file}: {n} cases");
}

#[test]
fn numeric_field_matches_read_delim() {
    check_numeric_field("numfield.txt", 30000);
}

#[test]
fn numeric_field_multibyte_matches_read_delim() {
    check_numeric_field("numfield_mb.txt", 3000);
}

/// simreads reads its numeric arguments with `r_strtod`, so that each is the double R's
/// `as.numeric()` (or the same literal in R code) gives: Rust's correctly rounded parser
/// differs for about 1 in 8,000 decimals with many digits.
#[test]
fn literal_matches_as_numeric() {
    use simreads::rmath::strtod::r_strtod;
    let d = std::fs::read_to_string(PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/rmath/literal.txt"))
        .expect("run ref_rmath.R first");
    let (mut n, mut rust_differs) = (0, 0);
    for line in d.lines() {
        let (want, s) = line.split_once('\t').unwrap();
        let (got, end) = r_strtod(s.as_bytes(), false);
        assert_eq!(end, s.len(), "{s}: not read to the end");
        assert!(same(got, f(want)), "{s}: R gives {want}, simreads {got:e}");
        if s.parse::<f64>().is_ok_and(|x| !same(x, got)) {
            rust_differs += 1;
        }
        n += 1;
    }
    assert!(n > 100000, "{n} cases");
    assert!(rust_differs > 0, "no case where R's parse differs from Rust's");
}
