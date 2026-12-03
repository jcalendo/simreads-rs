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

#[test]
fn sim_fragments_matches_r() {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/rmath/frag.txt");
    let d = std::fs::read_to_string(&p).unwrap_or_else(|_| {
        panic!(
            "missing {}: run `Rscript tests/validation/ref_frag.R tests/data/rmath`",
            p.display()
        )
    });
    let lines: Vec<&str> = d.lines().collect();
    let mut n = 0;
    for c in lines.chunks(8) {
        let h = vals(c[0], "case");
        let seed: i32 = h[0].parse().unwrap();
        let params = FragParams {
            library_size: h[1].parse().unwrap(),
            min: h[2].parse::<f64>().unwrap() as i32,
            max: h[3].parse::<f64>().unwrap() as i32,
            mean: h[4].parse().unwrap(),
            sd: h[5].parse().unwrap(),
        };
        let lens: Vec<i32> = vals(c[1], "len").iter().map(|s| s.parse().unwrap()).collect();
        let expr: Vec<f64> = vals(c[2], "expr").iter().map(|s| s.parse().unwrap()).collect();
        let want_nf: Vec<i32> = vals(c[3], "nfrag").iter().map(|s| s.parse().unwrap()).collect();
        let want_tx: Vec<u32> = vals(c[4], "tx").iter().map(|s| s.parse().unwrap()).collect();
        let want_fl: Vec<u32> = vals(c[5], "fl").iter().map(|s| s.parse().unwrap()).collect();
        let want_st: Vec<u32> = vals(c[6], "st").iter().map(|s| s.parse().unwrap()).collect();
        let want_next: f64 = vals(c[7], "next")[0].parse().unwrap();

        let mut rng = RRng::set_seed(seed);
        let f = sim_fragments(&mut rng, &lens, &expr, &params).unwrap();
        assert_eq!(f.n_fragments, want_nf, "case {seed}: n.fragments");
        assert_eq!(f.transcript, want_tx, "case {seed}: Transcript");
        assert_eq!(f.frag_len, want_fl, "case {seed}: FragmentLength");
        assert_eq!(f.start, want_st, "case {seed}: StartPosition");
        assert_eq!(
            runif01(&mut rng).to_bits(),
            want_next.to_bits(),
            "case {seed}: RNG stream position"
        );
        n += 1;
    }
    assert!(n >= 27, "cases checked: {n}");
}
