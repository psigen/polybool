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
//!
//! ## Quick start
//!
//! ```
//! use polybool::prelude::*;
//!
//! // Straight-edged regions.
//! let u = Region::rectangle(0.0, 0.0, 4.0, 4.0)
//!     .union(&Region::square(2.0, 2.0, 4.0))
//!     .unwrap();
//! assert_eq!(u.area(), 28.0);
//!
//! // Arc regions: a ring = disk minus a smaller disk. Query points stay off
//! // the y = 0 arc-junction line (the ray-not-through-vertex contract).
//! let ring = ArcRegion::disk(0, 0, 5).difference(&ArcRegion::disk(0, 0, 2));
//! assert!(ring.contains(3, 3));   // in the ring
//! assert!(!ring.contains(1, 1));  // in the hole
//! ```

#![forbid(unsafe_code)]

// Public API modules (their blessed entry points are re-exported below).
pub mod arc;
pub mod arcboolean;
pub mod arcregion;
pub mod boolean;
pub mod exact;
pub mod geom;
pub mod region;
pub mod scalar;
pub mod traits;

// Internal machinery: the exact number core, interval filter, and predicates are
// implementation detail, hidden from the public surface.
pub(crate) mod int;
pub(crate) mod interval;
pub(crate) mod oneroot;
pub(crate) mod predicates;
pub(crate) mod sweep;

// Test/fuzz-only PRNG: present only under `cfg(test)`, never in release builds
// or the public API.
#[cfg(test)]
pub(crate) mod rng;

// ----- crate-root facade: the blessed import path -----

// Line world.
pub use boolean::{boolean, Error, Op};
pub use region::{Contour, Region};
// Arc world.
pub use arc::{Arc, Circle};
pub use arcboolean::ExactArcRegion;
pub use arcregion::{ArcRegion, Edge};
// Shared geometry + the exact scalar.
pub use exact::Exact;
pub use geom::{EPoint, Orientation, Point};
pub use scalar::Scalar;
// Zero-copy input traits (implement these to feed an external buffer in place).
pub use traits::{ContourSource, PointRef, RegionSource, SegmentKind, SegmentView};

/// Everyday imports: `use polybool::prelude::*;`.
pub mod prelude {
    pub use crate::{
        Arc, ArcRegion, Circle, Contour, ContourSource, Edge, EPoint, Exact, ExactArcRegion, Op,
        Point, Region, RegionSource, Scalar,
    };
}
