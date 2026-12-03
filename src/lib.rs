//! simreads: a byte-exact Rust reimplementation of Rsubread's `simReads()` and `scanFasta()`.
//!
//! Original work: Rsubread by Wei Shi, Yang Liao and Gordon K. Smyth (GPL >= 3).
//! R's random-number and distribution code (R 4.6.2, The R Core Team, GPL >= 2) is ported
//! where needed to replay R's random stream. See CREDITS.md and docs/FIDELITY.md.

// Lints that conflict with emulating the C/R sources exactly:
// - numeric constants are copied digit for digit from R (they parse to the same doubles);
// - `!(x >= y)` comparisons keep C's NaN behaviour;
// - index loops mirror the R/C loops they port;
// - `LD::add` etc. are explicit, non-operator calls so every long-double step is visible.
#![allow(
    clippy::excessive_precision,
    clippy::approx_constant,
    clippy::neg_cmp_op_on_partial_ord
)]
#![allow(clippy::needless_range_loop, clippy::should_implement_trait)]

pub mod cio;
pub mod fasta;
pub mod fragments;
pub mod output;
pub mod reads;
pub mod rmath;
pub mod sim;
