//! Differential test: `sim_fragments` against `Rsubread:::.simFragments()`.
//! Reference data: `Rscript tests/validation/ref_frag.R tests/data/rmath`.

use simreads::fragments::{FragParams, sim_fragments};
use simreads::rmath::dist::runif01;
use simreads::rmath::rng::RRng;
use std::path::PathBuf;

fn vals<'a>(line: &'a str, key: &str) -> Vec<&'a str> {
    let mut it = line.split(' ');
    assert_eq!(it.next(), Some(key), "expected line starting with {key}");
    it.filter(|s| !s.is_empty()).collect()
}

fn take<'a>(it: &mut std::str::Lines<'a>, key: &str) -> Vec<&'a str> {
    vals(it.next().expect("truncated file"), key)
}

/// Checks `sim_fragments` against a file of cases from `ref_frag.R` / `ref_frag_fuzz.R`:
/// per case "case", "len", "expr", then either the result ("nfrag", "tx", "fl", "st",
/// "next") or "err <message>" where R stops. Returns (cases, errors).
fn check_file(name: &str, script: &str) -> (usize, usize) {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/rmath")
        .join(name);
    let d = std::fs::read_to_string(&p).unwrap_or_else(|_| {
        panic!(
            "missing {}: run `Rscript tests/validation/{script} tests/data/rmath`",
            p.display()
        )
    });
    let mut lines = d.lines();
    let (mut n, mut errs) = (0, 0);
    while let Some(first) = lines.next() {
        let h = vals(first, "case");
        let seed: i32 = h[0].parse().unwrap();
        let params = FragParams {
            library_size: h[1].parse().unwrap(),
            min: h[2].parse::<f64>().unwrap() as i32,
            max: h[3].parse::<f64>().unwrap() as i32,
            mean: h[4].parse().unwrap(),
            sd: h[5].parse().unwrap(),
        };
        let lens: Vec<i32> = take(&mut lines, "len").iter().map(|s| s.parse().unwrap()).collect();
        let expr: Vec<f64> = take(&mut lines, "expr").iter().map(|s| s.parse().unwrap()).collect();
        let mut rng = RRng::set_seed(seed);
        let got = sim_fragments(&mut rng, &lens, &expr, &params);
        n += 1;
        let line = lines.next().expect("truncated file");
        if let Some(msg) = line.strip_prefix("err ") {
            match got {
                Err(e) => assert!(
                    e.to_string().contains(msg),
                    "case {seed}: R stops with {msg:?}, simreads with {e}"
                ),
                Ok(_) => panic!("case {seed}: R stops with {msg:?}, simreads succeeds"),
            }
            errs += 1;
            continue;
        }
        let f = got.unwrap_or_else(|e| panic!("case {seed}: simreads fails ({e}), R succeeds"));
        let want_nf: Vec<i32> = vals(line, "nfrag").iter().map(|s| s.parse().unwrap()).collect();
        let want_tx: Vec<u32> = take(&mut lines, "tx").iter().map(|s| s.parse().unwrap()).collect();
        let want_fl: Vec<u32> = take(&mut lines, "fl").iter().map(|s| s.parse().unwrap()).collect();
        let want_st: Vec<u32> = take(&mut lines, "st").iter().map(|s| s.parse().unwrap()).collect();
        let want_next: f64 = take(&mut lines, "next")[0].parse().unwrap();
        assert_eq!(f.n_fragments, want_nf, "case {seed}: n.fragments");
        assert_eq!(f.transcript, want_tx, "case {seed}: Transcript");
        assert_eq!(f.frag_len, want_fl, "case {seed}: FragmentLength");
        assert_eq!(f.start, want_st, "case {seed}: StartPosition");
        assert_eq!(
            runif01(&mut rng).to_bits(),
            want_next.to_bits(),
            "case {seed}: RNG stream position"
        );
    }
    eprintln!("{name}: {n} cases, {errs} where R stops");
    (n, errs)
}

#[test]
fn sim_fragments_matches_r() {
    let (n, _) = check_file("frag.txt", "ref_frag.R");
    assert!(n >= 27, "cases checked: {n}");
}

/// Random cases over wide parameter ranges (`ref_frag_fuzz.R`, seeded).
#[test]
fn sim_fragments_fuzz_matches_r() {
    let (n, errs) = check_file("frag_fuzz.txt", "ref_frag_fuzz.R");
    assert!(n >= 1000 && n - errs >= 800, "cases checked: {n}, errors {errs}");
}
