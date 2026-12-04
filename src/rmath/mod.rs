//! Exact ports of the parts of R 4.6.2 that Rsubread's `.simFragments()` relies on.
//! Source: R 4.6.2 (GPL >= 2), The R Core Team. See CREDITS.md.

mod bd0_scale;
pub mod dgamma;
pub mod dist;
pub mod ld;
pub mod libm;
pub mod mbcs;
pub mod rng;
pub mod strtod;
pub mod typecvt;
pub mod vec;
