//! # polybool
//!
//! Exact 2D boolean operations (union, intersection, difference, XOR) on closed
//! regions whose boundary is a chain of straight line segments and circular
//! arcs.
//!
//! The design keeps all *topological* decisions exact and square-root-free —
//! every predicate reduces to the sign of a polynomial in the input coordinates
//! — and takes a `sqrt` only (if ever) when emitting numeric output
//! coordinates. See `docs/internals/` for the math and rationale.
//!
//! This crate has **zero required upstream dependencies**: the exact integer,
//! interval filter, one-root numbers, predicates, sweep, and test PRNG are all
//! in-house.

#![forbid(unsafe_code)]

pub mod arc;
pub mod arcboolean;
pub mod arcregion;
pub mod boolean;

pub use boolean::{boolean, Op};
pub use region::{Contour, Region};
pub use traits::{ContourSource, RegionSource};

pub mod exact;
pub mod geom;
pub mod int;
pub mod interval;
pub mod oneroot;
pub mod predicates;
pub mod region;
pub mod scalar;
pub mod sweep;
pub mod traits;

// Test/fuzz-only utilities are compiled in all builds for now (small, no deps);
// gated tighter later if needed.
pub mod rng;
