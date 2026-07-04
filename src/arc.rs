//! Circles, one-root points, and exact circle/line intersection (milestone M8).
//!
//! A [`Circle`] has a **rational** center and **rational squared radius** — the
//! exact-friendly canonical form (CGAL's `Arr_circle_segment_traits_2` model).
//! Intersection points then have coordinates of the form `p + q√s` (a one-root
//! number, see [`OneRoot`]), represented in homogeneous form by [`ArcPoint`].
//!
//! The whole point: intersections are found via the **radical line** (linear,
//! rational) reduced to line∩circle (one quadratic), so a single `√s` appears
//! and every downstream predicate is a one-root sign — no nested radicals, no
//! floating `sqrt`.

use crate::exact::Exact;
use crate::geom::EPoint;
use crate::oneroot::OneRoot;
use core::cmp::Ordering;

/// A circle with rational center and rational squared radius.
#[derive(Clone, Debug)]
pub struct Circle {
    pub cx: Exact,
    pub cy: Exact,
    pub r2: Exact,
}

impl Circle {
    pub fn new(cx: Exact, cy: Exact, r2: Exact) -> Self {
        debug_assert!(r2.sign() != Ordering::Less);
        Circle { cx, cy, r2 }
    }
}

/// A point in homogeneous coordinates `(x, y, w)` = affine `(x/w, y/w)`, where
/// `x, y` may be one-root numbers and `w` is a positive rational. Rational
/// (line-arrangement) points embed here with `q = 0`.
#[derive(Clone, Debug)]
pub struct ArcPoint {
    pub x: OneRoot,
    pub y: OneRoot,
    pub w: Exact,
}

impl ArcPoint {
    /// Embed an exact (rational, homogeneous) point.
    pub fn from_epoint(p: &EPoint) -> Self {
        ArcPoint {
            x: OneRoot::rational(p.x.clone()),
            y: OneRoot::rational(p.y.clone()),
            w: p.w.clone(),
        }
    }

    /// Is this point exactly on the given circle? `(x/w − cx)² + (y/w − cy)² = r²`,
    /// evaluated after clearing `w` (so it stays a single one-root sign).
    pub fn on_circle(&self, c: &Circle) -> bool {
        // (x − cx·w)² + (y − cy·w)² − r²·w² == 0
        let w = OneRoot::rational(self.w.clone());
        let dx = self.x.sub(&OneRoot::rational(&c.cx * &self.w));
        let dy = self.y.sub(&OneRoot::rational(&c.cy * &self.w));
        let lhs = dx.mul(&dx).add(&dy.mul(&dy));
        let r2w2 = OneRoot::rational(&(&c.r2 * &self.w) * &self.w);
        let _ = w;
        lhs.sub(&r2w2).sign() == Ordering::Equal
    }

    /// Lossy affine `f64` view (debug/tests).
    pub fn to_f64(&self) -> (f64, f64) {
        let w = self.w.to_f64();
        (self.x.to_f64() / w, self.y.to_f64() / w)
    }
}

/// Result of intersecting two circles (or a line and a circle).
// The point-carrying variants are larger than the empty ones; this enum is a
// short-lived return value, so we keep the ergonomic (unboxed) form.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug)]
pub enum CircleX {
    /// No intersection.
    None,
    /// Tangent: a single (rational) point.
    Tangent(ArcPoint),
    /// Two intersection points.
    Two(ArcPoint, ArcPoint),
    /// The two circles are identical (coincident) — infinitely many points.
    Same,
}

/// Intersect two circles exactly.
pub fn circle_circle(c0: &Circle, c1: &Circle) -> CircleX {
    // Radical line: A x + B y + K = 0, obtained by subtracting the two circle
    // equations (the quadratic terms cancel).
    let a = &Exact::from_i64(2) * &(&c1.cx - &c0.cx);
    let b = &Exact::from_i64(2) * &(&c1.cy - &c0.cy);
    let k = &(&(&(&c0.cx * &c0.cx) - &(&c1.cx * &c1.cx))
        + &(&(&c0.cy * &c0.cy) - &(&c1.cy * &c1.cy)))
        - &(&c0.r2 - &c1.r2);

    if a.sign() == Ordering::Equal && b.sign() == Ordering::Equal {
        // Concentric.
        return if c0.r2 == c1.r2 {
            CircleX::Same
        } else {
            CircleX::None
        };
    }
    line_circle(&a, &b, &k, c0)
}

/// Intersect the line `A·x + B·y + K = 0` with a circle, exactly.
pub fn line_circle(a: &Exact, b: &Exact, k: &Exact, c: &Circle) -> CircleX {
    // L2 = A² + B² > 0 ; g = A·cx + B·cy + K (signed distance × √L2)
    let l2 = &(a * a) + &(b * b);
    let g = &(&(a * &c.cx) + &(b * &c.cy)) + k;
    // Foot of perpendicular numerators (over denominator L2):
    //   Fx = cx·L2 − A·g,  Fy = cy·L2 − B·g
    let fx = &(&c.cx * &l2) - &(a * &g);
    let fy = &(&c.cy * &l2) - &(b * &g);
    // Discriminant: disc = r²·L2 − g²  (≥ 0 ⟺ real intersection)
    let disc = &(&c.r2 * &l2) - &(&g * &g);
    match disc.sign() {
        Ordering::Less => CircleX::None,
        Ordering::Equal => CircleX::Tangent(ArcPoint {
            x: OneRoot::rational(fx),
            y: OneRoot::rational(fy),
            w: l2,
        }),
        Ordering::Greater => {
            // Points: X = Fx ∓ B√disc, Y = Fy ± A√disc, over W = L2.
            let p_plus = ArcPoint {
                x: OneRoot::new(fx.clone(), -b.clone(), disc.clone()),
                y: OneRoot::new(fy.clone(), a.clone(), disc.clone()),
                w: l2.clone(),
            };
            let p_minus = ArcPoint {
                x: OneRoot::new(fx, b.clone(), disc.clone()),
                y: OneRoot::new(fy, -a.clone(), disc),
                w: l2,
            };
            CircleX::Two(p_plus, p_minus)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn e(v: i64) -> Exact {
        Exact::from_i64(v)
    }
    fn circ(cx: i64, cy: i64, r2: i64) -> Circle {
        Circle::new(e(cx), e(cy), e(r2))
    }

    #[test]
    fn two_unit_circles_intersect_at_sqrt3() {
        // (0,0) r²=1 and (1,0) r²=1 meet at (1/2, ±√3/2).
        let x = circle_circle(&circ(0, 0, 1), &circ(1, 0, 1));
        match x {
            CircleX::Two(p, q) => {
                // Both points lie exactly on both circles.
                assert!(p.on_circle(&circ(0, 0, 1)) && p.on_circle(&circ(1, 0, 1)));
                assert!(q.on_circle(&circ(0, 0, 1)) && q.on_circle(&circ(1, 0, 1)));
                // Numeric sanity.
                let (px, py) = p.to_f64();
                let (qx, qy) = q.to_f64();
                assert!((px - 0.5).abs() < 1e-12 && (qx - 0.5).abs() < 1e-12);
                assert!((py.abs() - (3f64).sqrt() / 2.0).abs() < 1e-12);
                assert!((py + qy).abs() < 1e-12); // symmetric ±
            }
            other => panic!("expected two points, got {other:?}"),
        }
    }

    #[test]
    fn tangent_circles() {
        // (0,0) r²=1 and (2,0) r²=1 touch at (1,0).
        match circle_circle(&circ(0, 0, 1), &circ(2, 0, 1)) {
            CircleX::Tangent(p) => {
                assert_eq!(p.to_f64(), (1.0, 0.0));
                assert!(p.on_circle(&circ(0, 0, 1)) && p.on_circle(&circ(2, 0, 1)));
            }
            other => panic!("expected tangent, got {other:?}"),
        }
    }

    #[test]
    fn separate_and_concentric() {
        // Far apart.
        assert!(matches!(
            circle_circle(&circ(0, 0, 1), &circ(5, 0, 1)),
            CircleX::None
        ));
        // Concentric, different radii → none.
        assert!(matches!(
            circle_circle(&circ(0, 0, 1), &circ(0, 0, 4)),
            CircleX::None
        ));
        // Identical.
        assert!(matches!(
            circle_circle(&circ(3, 3, 9), &circ(3, 3, 9)),
            CircleX::Same
        ));
        // One inside the other, no touch.
        assert!(matches!(
            circle_circle(&circ(0, 0, 100), &circ(1, 0, 1)),
            CircleX::None
        ));
    }

    #[test]
    fn line_through_circle() {
        // Horizontal line y = 0 (0·x + 1·y + 0 = 0) through unit circle at origin
        // → (±1, 0).
        match line_circle(&e(0), &e(1), &e(0), &circ(0, 0, 1)) {
            CircleX::Two(p, q) => {
                assert!(p.on_circle(&circ(0, 0, 1)) && q.on_circle(&circ(0, 0, 1)));
                let xs = [p.to_f64().0, q.to_f64().0];
                assert!(xs.iter().any(|&x| (x - 1.0).abs() < 1e-12));
                assert!(xs.iter().any(|&x| (x + 1.0).abs() < 1e-12));
            }
            other => panic!("expected two, got {other:?}"),
        }
        // Tangent line y = 1 (0·x + 1·y − 1 = 0) touches unit circle at (0,1).
        match line_circle(&e(0), &e(1), &e(-1), &circ(0, 0, 1)) {
            CircleX::Tangent(p) => assert_eq!(p.to_f64(), (0.0, 1.0)),
            other => panic!("expected tangent, got {other:?}"),
        }
        // Line y = 2 misses the unit circle.
        assert!(matches!(
            line_circle(&e(0), &e(1), &e(-2), &circ(0, 0, 1)),
            CircleX::None
        ));
    }

    #[test]
    fn on_circle_rejects_off_points() {
        let c = circ(0, 0, 1);
        // (2, 0) is not on the unit circle.
        let off = ArcPoint::from_epoint(&EPoint::affine(e(2), e(0)));
        assert!(!off.on_circle(&c));
        // (1, 0) is.
        let on = ArcPoint::from_epoint(&EPoint::affine(e(1), e(0)));
        assert!(on.on_circle(&c));
    }

    #[test]
    fn irrational_intersection_is_exactly_on_circle() {
        // Two circles whose intersection coordinates are genuinely irrational;
        // the exact on_circle test must still be exact (== 0).
        let c0 = circ(0, 0, 4); // radius 2
        let c1 = circ(3, 0, 4);
        if let CircleX::Two(p, q) = circle_circle(&c0, &c1) {
            for pt in [&p, &q] {
                assert!(pt.on_circle(&c0), "exactly on c0");
                assert!(pt.on_circle(&c1), "exactly on c1");
            }
        } else {
            panic!("expected two intersection points");
        }
    }
}
