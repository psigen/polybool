//! Zero-copy input traits (milestone M3, plan §3).
//!
//! An external data layout implements [`RegionSource`] / [`ContourSource`] to be
//! read **in place** — no copy into an intermediate structure. Accessors return
//! small borrowed views; coordinates come back as [`Cow`] so an adapter that
//! borrows (the common case) pays nothing, while an adapter that computes
//! coordinates on the fly (e.g. applying a transform) can return owned values.
//!
//! The concrete POD [`Region`](crate::region::Region) implements these traits,
//! and so can a `&[[T; 2]]` slice, an FFI struct-of-arrays, etc.

use crate::geom::Point;
use crate::scalar::Scalar;
use std::borrow::Cow;

/// How a boundary segment curves — a straight `Line` or one of two arc forms.
/// The POD [`Contour`](crate::region::Contour) stores one of these per edge
/// explicitly (no magic-zero convention).
///
/// `Arc { bulge }` is the DXF convention (`bulge = tan(¼·included-angle)`, signed
/// CCW-positive). `ArcCenter` is the exact-friendly alternative (a rational
/// center gives a rational supporting circle). Arc variants are accepted at the
/// boundary now but only exercised from milestone M8 onward.
#[derive(Clone, Debug, PartialEq)]
pub enum SegmentKind<T> {
    Line,
    Arc { bulge: T },
    ArcCenter { cx: T, cy: T, ccw: bool },
}

/// A borrowed view of one point's coordinates.
#[derive(Clone, Debug)]
pub struct PointRef<'a, T: Clone> {
    pub x: Cow<'a, T>,
    pub y: Cow<'a, T>,
}

impl<'a, T: Scalar> PointRef<'a, T> {
    /// Borrowing constructor (zero-copy).
    pub fn borrowed(x: &'a T, y: &'a T) -> Self {
        PointRef { x: Cow::Borrowed(x), y: Cow::Borrowed(y) }
    }
    /// Owned constructor (for adapters that compute coordinates).
    pub fn owned(x: T, y: T) -> Self {
        PointRef { x: Cow::Owned(x), y: Cow::Owned(y) }
    }
    /// Materialize an owned [`Point`].
    pub fn to_point(&self) -> Point<T> {
        Point::new(self.x.clone().into_owned(), self.y.clone().into_owned())
    }
}

/// A borrowed view of one directed segment: `start → end` with its curve kind.
#[derive(Clone, Debug)]
pub struct SegmentView<'a, T: Clone> {
    pub start: PointRef<'a, T>,
    pub end: PointRef<'a, T>,
    pub kind: SegmentKind<T>,
}

/// One closed boundary loop, read via index accessors.
pub trait ContourSource {
    type Scalar: Scalar;

    /// Number of vertices (== number of edges for a closed contour).
    fn num_vertices(&self) -> usize;

    /// Whether the contour is closed (default `true`). Boolean ops require closed.
    fn is_closed(&self) -> bool {
        true
    }

    /// The `i`-th vertex.
    fn vertex(&self, i: usize) -> PointRef<'_, Self::Scalar>;

    /// The `i`-th segment, from vertex `i` to vertex `(i+1) mod n`.
    fn segment(&self, i: usize) -> SegmentView<'_, Self::Scalar>;
}

/// A region: a set of oriented contours (CCW = solid, CW = hole).
pub trait RegionSource {
    type Scalar: Scalar;
    type Contour<'a>: ContourSource<Scalar = Self::Scalar>
    where
        Self: 'a;

    /// Number of contours.
    fn num_contours(&self) -> usize;

    /// A borrowed view of the `i`-th contour.
    fn contour(&self, i: usize) -> Self::Contour<'_>;
}
