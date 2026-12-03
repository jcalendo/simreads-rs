# Contributing

`simreads` has one requirement above all others: **for the same inputs and
seed, its decompressed FASTQ must be byte-identical to the pinned Rsubread
version's.** Speed comes second. New features that Rsubread does not have are
out of scope.

## Reporting a difference from Rsubread

A difference is a bug in `simreads`, even if Rsubread's behaviour looks wrong.
Please include:

* the R code (`set.seed(...)`, `simReads(...)`), the `simreads` command, and
  the versions of R, Rsubread and `simreads`;
* the inputs, or the smallest inputs that show the difference;
* the first differing line (`cmp <(zcat a_R1.fastq.gz) <(zcat b_R1.fastq.gz)`).

## Bugs in Rsubread itself

If you find a bug in Rsubread, `simreads` keeps Rsubread's behaviour (or fails
loudly where it is undefined) and documents it in `docs/FIDELITY.md`. Reproduce
it by hand in R before reporting it upstream, and report it to the Rsubread
maintainers yourself, through the Bioconductor support site or the package's
issue tracker. Do not file reports automatically.

## Making a change

1. Read [docs/FIDELITY.md](docs/FIDELITY.md) and cite the line of the R or C
   source you are emulating in a comment.
2. Run the checks. All must pass with no byte differences:

   ```sh
   cargo fmt --check && cargo clippy --release --all-targets -- -D warnings
   Rscript tests/validation/ref_rmath.R tests/data/rmath
   Rscript tests/validation/ref_frag.R tests/data/rmath
   cargo test --release
   tests/validation/diff_scan.sh out/scan tests/data/edge/*.fa*
   tests/validation/run_sim_grid.sh out/grid
   ```

   For changes to the read generator, the fragment model or performance work,
   also run `tests/validation/run_real.sh` (see
   [docs/VALIDATION.md](docs/VALIDATION.md)).
3. Add a test that would fail without your change. A test that only checks
   `simreads` against itself does not count.
4. Record the change in [CHANGELOG.md](CHANGELOG.md).

## Moving to a new Rsubread or R version

Follow the upgrade policy in [docs/VALIDATION.md](docs/VALIDATION.md). In
short: diff the upstream sources against the pinned versions, update the
ports, re-run the whole validation, and update the pinned versions everywhere
they appear (README, CREDITS, VALIDATION, CI).

## Use of AI tools

AI-assisted contributions are welcome. Say so in the pull request, and say how
you checked the result. The same differential tests apply to every change.

## Licence

Contributions are accepted under GPL-3.0-or-later.
