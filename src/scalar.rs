//! Coordinate scalar abstraction (milestone M0).
//!
//! The algorithm is generic over the coordinate number type. Crucially, all
//! predicate *arithmetic* happens in [`Interval`] (filter) and [`Exact`]
//! (fallback) — never on the coordinate type itself — so a coordinate scalar
//! does not need `Add`/`Mul`/`Neg`. It only needs to:
//!   * order (`PartialOrd`),
//!   * promote **losslessly** into the exact domain ([`to_exact`]) — this is the
//!     bridge that makes the exact kernel correct for any coordinate type, and
//!   * promote into an interval for the filter ([`to_interval`]).
//!
//! `from_f64`/`to_f64` are lossy conveniences for constructing literals and
//! viewing results; they are **never** on the correctness path.
//!
//! Implemented for `f64` (exact via dyadic) and the integer types (exact,
//! `e = 0`). A fixed-point or exact-rational coordinate type can implement this
//! the same way.
//!
//! [`Interval`]: crate::interval::Interval
//! [`Exact`]: crate::exact::Exact
//! [`to_exact`]: Scalar::to_exact

use crate::exact::Exact;
use crate::interval::Interval;

/// A coordinate number type usable with the exact kernel.
pub trait Scalar: Clone + PartialOrd + core::fmt::Debug {
    /// Lossless promotion into the exact dyadic domain. This is the contract
    /// that guarantees exact predicates: it must lose no information.
    fn to_exact(&self) -> Exact;

    /// Promotion into a filter interval that is guaranteed to contain the value.
    fn to_interval(&self) -> Interval;

    /// Lossy construction from `f64` (literals, defaults). Never on the
    /// correctness path.
    fn from_f64(x: f64) -> Self;

    /// Lossy `f64` view (hints, output, debug). Never on the correctness path.
    fn to_f64(&self) -> f64;
}

impl Scalar for f64 {
    fn to_exact(&self) -> Exact {
        Exact::from_f64(*self)
    }
    fn to_interval(&self) -> Interval {
        Interval::point(*self)
    }
    fn from_f64(x: f64) -> Self {
        x
    }
    fn to_f64(&self) -> f64 {
        *self
    }
}

impl Scalar for i64 {
    fn to_exact(&self) -> Exact {
        Exact::from_i64(*self)
    }
    fn to_interval(&self) -> Interval {
        // i64 up to 2^53 is exact as f64; beyond that widen by one ULP so the
        // interval still contains the true integer.
        let x = *self as f64;
        if self.unsigned_abs() < (1u64 << 53) {
            Interval::point(x)
        } else {
            Interval { lo: x.next_down(), hi: x.next_up() }
        }
    }
    fn from_f64(x: f64) -> Self {
        x as i64
    }
    fn to_f64(&self) -> f64 {
        *self as f64
    }
}

impl Scalar for i32 {
    fn to_exact(&self) -> Exact {
        Exact::from_i64(*self as i64)
    }
    fn to_interval(&self) -> Interval {
        Interval::point(*self as f64) // exact: |i32| < 2^53
    }
    fn from_f64(x: f64) -> Self {
        x as i32
    }
    fn to_f64(&self) -> f64 {
        *self as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::cmp::Ordering;

    #[test]
    fn f64_promotes_exactly() {
        assert_eq!(Scalar::to_exact(&0.5).sign(), Ordering::Greater);
        assert_eq!(Scalar::to_exact(&0.0).sign(), Ordering::Equal);
        let i = Scalar::to_interval(&3.25);
        assert_eq!(i.lo, 3.25);
        assert_eq!(i.hi, 3.25);
    }

    #[test]
    fn i64_promotes_exactly_including_large() {
        // A large i64 not exactly representable as f64 still gets a containing interval.
        let big: i64 = (1i64 << 60) + 1;
        let iv = Scalar::to_interval(&big);
        assert!(iv.lo <= big as f64);
        assert!(iv.hi >= big as f64);
        // Exact promotion is truly exact: (2^60 + 1) - 2^60 == 1.
        let e = Scalar::to_exact(&big);
        let base = Exact::from_i64(1i64 << 60);
        assert_eq!((&e - &base).sign(), Ordering::Greater);
        assert_eq!(&e - &base, Exact::from_i64(1));
    }
}
