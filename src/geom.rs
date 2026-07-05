//! Core geometric value types: [`Orientation`], the input [`Point`], and the
//! exact homogeneous point [`EPoint`].
//!
//! Line–line intersections have rational coordinates that generally can't be
//! stored in the input scalar (two integer segments can cross at a non-integer
//! rational point). We represent such points in **homogeneous** coordinates
//! `(x, y, w)` meaning the affine point `(x/w, y/w)`, with `x, y, w: Exact`. This
//! is the classic exact-geometry trick: the intersection is a cross product
//! (multiplications only — **no division**), and predicates on homogeneous
//! points remain polynomial sign tests.

use crate::exact::Exact;
use core::cmp::Ordering;

/// Orientation of an ordered point triple (the sign of the cross product).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Orientation {
    /// Clockwise / right turn / negative cross product.
    Cw,
    /// Collinear / zero cross product.
    Collinear,
    /// Counter-clockwise / left turn / positive cross product.
    Ccw,
}

impl Orientation {
    /// Map a sign ordering (value vs zero) to an orientation.
    pub fn from_sign(o: Ordering) -> Self {
        match o {
            Ordering::Greater => Orientation::Ccw,
            Ordering::Less => Orientation::Cw,
            Ordering::Equal => Orientation::Collinear,
        }
    }

    /// The opposite turn (`Ccw ↔ Cw`, `Collinear` fixed).
    pub fn reversed(self) -> Self {
        match self {
            Orientation::Cw => Orientation::Ccw,
            Orientation::Ccw => Orientation::Cw,
            Orientation::Collinear => Orientation::Collinear,
        }
    }
}

/// An input point with coordinates in the caller's scalar type.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Point<T> {
    pub x: T,
    pub y: T,
}

impl<T> Point<T> {
    pub fn new(x: T, y: T) -> Self {
        Point { x, y }
    }
}

/// An exact point in homogeneous coordinates `(x, y, w)` = affine `(x/w, y/w)`.
///
/// Invariant maintained by the constructors: `w > 0` (a point with `w == 0` is a
/// point at infinity and is never produced for a real intersection). Keeping
/// `w > 0` lets orientation/compare tests read signs directly.
#[derive(Clone, Debug)]
pub struct EPoint {
    pub x: Exact,
    pub y: Exact,
    pub w: Exact,
}

impl EPoint {
    /// An affine point `(x, y)` with `w = 1`.
    pub fn affine(x: Exact, y: Exact) -> Self {
        EPoint { x, y, w: Exact::one() }
    }

    /// A homogeneous point, normalized so that `w > 0`.
    pub(crate) fn homogeneous(x: Exact, y: Exact, w: Exact) -> Self {
        match w.sign() {
            Ordering::Less => EPoint { x: -x, y: -y, w: -w },
            _ => EPoint { x, y, w },
        }
    }

    /// From an input point (exactly).
    pub(crate) fn from_point<T: crate::scalar::Scalar>(p: &Point<T>) -> Self {
        EPoint::affine(p.x.to_exact(), p.y.to_exact())
    }

    /// Orientation of `(p, q, r)` as the sign of the 3×3 homogeneous
    /// determinant. With all `w > 0` this is exactly the affine orientation.
    pub(crate) fn orient2d(p: &EPoint, q: &EPoint, r: &EPoint) -> Orientation {
        // det = x_p (y_q w_r − w_q y_r)
        //     − y_p (x_q w_r − w_q x_r)
        //     + w_p (x_q y_r − y_q x_r)
        let t1 = &p.x * &(&(&q.y * &r.w) - &(&q.w * &r.y));
        let t2 = &p.y * &(&(&q.x * &r.w) - &(&q.w * &r.x));
        let t3 = &p.w * &(&(&q.x * &r.y) - &(&q.y * &r.x));
        let det = &(&t1 - &t2) + &t3;
        Orientation::from_sign(det.sign())
    }

    /// Lexicographic compare by x then y (exact). `w > 0` on both, so
    /// `x_p/w_p ⋛ x_q/w_q ⟺ x_p·w_q ⋛ x_q·w_p`.
    pub(crate) fn compare_xy(p: &EPoint, q: &EPoint) -> Ordering {
        let lhs = &p.x * &q.w;
        let rhs = &q.x * &p.w;
        match lhs.cmp(&rhs) {
            Ordering::Equal => {
                let lhs = &p.y * &q.w;
                let rhs = &q.y * &p.w;
                lhs.cmp(&rhs)
            }
            other => other,
        }
    }

    /// Exact equality of the represented affine points.
    pub(crate) fn same_point(p: &EPoint, q: &EPoint) -> bool {
        EPoint::compare_xy(p, q) == Ordering::Equal
            && (&p.y * &q.w).cmp(&(&q.y * &p.w)) == Ordering::Equal
    }

    /// The midpoint of two points, exactly.
    pub(crate) fn midpoint(p: &EPoint, q: &EPoint) -> EPoint {
        // ((px·qw + qx·pw), (py·qw + qy·pw), 2·pw·qw)
        let x = &(&p.x * &q.w) + &(&q.x * &p.w);
        let y = &(&p.y * &q.w) + &(&q.y * &p.w);
        let w = &(&Exact::from_i64(2) * &p.w) * &q.w;
        EPoint::homogeneous(x, y, w)
    }

    /// The affine direction vector of `p → q`, scaled by the (positive) common
    /// denominator `p.w·q.w`, i.e. `(qx·pw − px·qw, qy·pw − py·qw)`. Direction and
    /// sign are preserved (the scale factor is positive).
    pub(crate) fn direction(p: &EPoint, q: &EPoint) -> (Exact, Exact) {
        let dx = &(&q.x * &p.w) - &(&p.x * &q.w);
        let dy = &(&q.y * &p.w) - &(&p.y * &q.w);
        (dx, dy)
    }

    /// Lossy affine `f64` view (debug/hints only).
    pub fn to_f64(&self) -> (f64, f64) {
        let w = self.w.to_f64();
        (self.x.to_f64() / w, self.y.to_f64() / w)
    }
}
