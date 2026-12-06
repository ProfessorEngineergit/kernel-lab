//! bzk, prototype 1: polyhedral solids, booleans by per-face 2D overlays against the other solid's
//! cross-sections, B-rep assembly by welding. Deliberately simple; measured, then replaced where
//! it falls short (see results.md).

pub mod brep;
pub mod fxhash;
pub mod poly;

pub use poly::{Face, Solid};
