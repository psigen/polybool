//! Filtered exact geometric predicates for line segments (milestone M2).
//!
//! Each predicate tries the [`Interval`] filter first and falls back to exact
//! [`Exact`] evaluation only when the sign is uncertain. All are polynomial sign
//! tests — no `sqrt`, no division.

use crate::geom::{EPoint, Orientation, Point};
use crate::scalar::Scalar;
use core::cmp::Ordering;

/// Orientation of `(a, b, c)` = sign of `(b−a) × (c−a)`. Filtered, exact on tie.
pub fn orient2d<T: Scalar>(a: &Point<T>, b: &Point<T>, c: &Point<T>) -> Orientation {
    // Filter: interval evaluation of the determinant.
    let ax = a.x.to_interval();
    let ay = a.y.to_interval();
    let bx = b.x.to_interval();
    let by = b.y.to_interval();
    let cx = c.x.to_interval();
    let cy = c.y.to_interval();
    let det = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    if let Some(s) = det.certain_sign() {
        return Orientation::from_sign(s);
    }
    // Exact fallback.
    EPoint::orient2d(
        &EPoint::from_point(a),
        &EPoint::from_point(b),
        &EPoint::from_point(c),
    )
}

/// Lexicographic comparison of two input points by x then y.
///
/// Exact: the comparison is on the coordinate values themselves, which the
/// scalar's own ordering decides exactly. Inputs are validated finite, so the
/// partial order is total here.
#[allow(dead_code)]
pub fn compare_xy<T: Scalar>(a: &Point<T>, b: &Point<T>) -> Ordering {
    match a.x.partial_cmp(&b.x).expect("finite coordinates") {
        Ordering::Equal => a.y.partial_cmp(&b.y).expect("finite coordinates"),
        other => other,
    }
}

/// Result of intersecting two closed line segments.
#[derive(Clone, Debug)]
pub enum SegIntersection {
    /// No intersection.
    None,
    /// A single shared point (a proper crossing, or a touch at an endpoint).
    Point(EPoint),
    /// Collinear overlap: the two endpoints of the shared sub-segment, ordered
    /// by [`compare_xy`].
    Overlap(EPoint, EPoint),
}

/// Homogeneous intersection point of the two *lines* through `(a1,a2)` and
/// `(b1,b2)`. `w == 0` in the result means the lines are parallel.
fn line_cross(a1: &EPoint, a2: &EPoint, b1: &EPoint, b2: &EPoint) -> EPoint {
    // Line through affine points has coefficients (A, B, C) with A x + B y + C = 0:
    //   A = y1 − y2,  B = x2 − x1,  C = x1 y2 − x2 y1.
    // Our inputs here are affine (w = 1), so use their x/y directly.
    let a_coef = |p: &EPoint, q: &EPoint| {
        let a = &p.y - &q.y;
        let b = &q.x - &p.x;
        let c = &(&p.x * &q.y) - &(&q.x * &p.y);
        (a, b, c)
    };
    let (aa, ab, ac) = a_coef(a1, a2);
    let (ba, bb, bc) = a_coef(b1, b2);
    // Intersection = cross product of the two lines.
    let x = &(&ab * &bc) - &(&bb * &ac);
    let y = &(&ac * &ba) - &(&bc * &aa);
    let w = &(&aa * &bb) - &(&ba * &ab);
    EPoint::homogeneous(x, y, w)
}

/// Is affine point `p` within the axis-aligned bounding box of segment
/// `(s1, s2)`? (Used, together with collinearity, as an on-segment test.)
#[allow(dead_code)]
fn in_bbox<T: Scalar>(p: &EPoint, s1: &Point<T>, s2: &Point<T>) -> bool {
    let e1 = EPoint::from_point(s1);
    let e2 = EPoint::from_point(s2);
    let within = |pc: Ordering, a: Ordering| {
        // p between the two ends means the two comparisons disagree, or p equals an end.
        pc == Ordering::Equal || a == Ordering::Equal || pc != a
    };
    within(cmp_x(p, &e1), cmp_x(p, &e2)) && within(cmp_y(p, &e1), cmp_y(p, &e2))
}

/// Intersect two closed line segments `(a1,a2)` and `(b1,b2)`.
#[allow(dead_code)]
pub fn segment_intersection<T: Scalar>(
    a1: &Point<T>,
    a2: &Point<T>,
    b1: &Point<T>,
    b2: &Point<T>,
) -> SegIntersection {
    let d1 = orient2d(b1, b2, a1);
    let d2 = orient2d(b1, b2, a2);
    let d3 = orient2d(a1, a2, b1);
    let d4 = orient2d(a1, a2, b2);

    let straddle = |x: Orientation, y: Orientation| {
        x != Orientation::Collinear && y != Orientation::Collinear && x != y
    };

    // Proper crossing: each segment straddles the other's supporting line.
    if straddle(d1, d2) && straddle(d3, d4) {
        let p = line_cross(
            &EPoint::from_point(a1),
            &EPoint::from_point(a2),
            &EPoint::from_point(b1),
            &EPoint::from_point(b2),
        );
        return SegIntersection::Point(p);
    }

    // Collinear case: all four orientations are Collinear.
    if d1 == Orientation::Collinear
        && d2 == Orientation::Collinear
        && d3 == Orientation::Collinear
        && d4 == Orientation::Collinear
    {
        return collinear_overlap(a1, a2, b1, b2);
    }

    // Touch at an endpoint: one endpoint of one segment lies on the other.
    // Check each of the four endpoints for collinearity + within the other bbox.
    let a1e = EPoint::from_point(a1);
    let a2e = EPoint::from_point(a2);
    let b1e = EPoint::from_point(b1);
    let b2e = EPoint::from_point(b2);
    if d1 == Orientation::Collinear && in_bbox(&a1e, b1, b2) {
        return SegIntersection::Point(a1e);
    }
    if d2 == Orientation::Collinear && in_bbox(&a2e, b1, b2) {
        return SegIntersection::Point(a2e);
    }
    if d3 == Orientation::Collinear && in_bbox(&b1e, a1, a2) {
        return SegIntersection::Point(b1e);
    }
    if d4 == Orientation::Collinear && in_bbox(&b2e, a1, a2) {
        return SegIntersection::Point(b2e);
    }

    SegIntersection::None
}

/// Overlap of two collinear segments. Returns the shared sub-segment (or `None`
/// if they only touch at a single shared endpoint / are disjoint on the line).
#[allow(dead_code)]
fn collinear_overlap<T: Scalar>(
    a1: &Point<T>,
    a2: &Point<T>,
    b1: &Point<T>,
    b2: &Point<T>,
) -> SegIntersection {
    // Order each segment's endpoints, then the overlap is [max(los), min(his)].
    let a1e = EPoint::from_point(a1);
    let a2e = EPoint::from_point(a2);
    let b1e = EPoint::from_point(b1);
    let b2e = EPoint::from_point(b2);
    let (alo, ahi) = order(a1e, a2e);
    let (blo, bhi) = order(b1e, b2e);
    // lo = max(alo, blo); hi = min(ahi, bhi).
    let lo = if EPoint::compare_xy(&alo, &blo) == Ordering::Less { blo } else { alo };
    let hi = if EPoint::compare_xy(&ahi, &bhi) == Ordering::Less { ahi } else { bhi };
    match EPoint::compare_xy(&lo, &hi) {
        Ordering::Less => SegIntersection::Overlap(lo, hi),
        Ordering::Equal => SegIntersection::Point(lo), // touch at a single point
        Ordering::Greater => SegIntersection::None,    // disjoint along the line
    }
}

#[allow(dead_code)]
fn order(p: EPoint, q: EPoint) -> (EPoint, EPoint) {
    if EPoint::compare_xy(&p, &q) == Ordering::Greater {
        (q, p)
    } else {
        (p, q)
    }
}

/// Exact lexicographic (x then y) comparison of two exact homogeneous points.
pub fn compare_xy_e(a: &EPoint, b: &EPoint) -> Ordering {
    match cmp_x(a, b) {
        Ordering::Equal => cmp_y(a, b),
        other => other,
    }
}

/// Is exact point `p` within the bounding box of exact segment `(s1, s2)`?
fn in_bbox_e(p: &EPoint, s1: &EPoint, s2: &EPoint) -> bool {
    let within = |pc: Ordering, a: Ordering| pc == Ordering::Equal || a == Ordering::Equal || pc != a;
    within(cmp_x(p, s1), cmp_x(p, s2)) && within(cmp_y(p, s1), cmp_y(p, s2))
}

/// Does exact point `p` lie in the **open interior** of exact segment `(s1, s2)`
/// (collinear and strictly between the endpoints)?
#[allow(dead_code)]
pub fn contains_interior_e(s1: &EPoint, s2: &EPoint, p: &EPoint) -> bool {
    EPoint::orient2d(s1, s2, p) == Orientation::Collinear
        && compare_xy_e(s1, p) == Ordering::Less
        && compare_xy_e(p, s2) == Ordering::Less
}

/// Intersect two closed segments given as exact homogeneous endpoints. Mirrors
/// [`segment_intersection`] but on `EPoint`s, for the sweep and brute-force
/// reference (both use exact orientation, so they agree by construction).
pub fn segment_intersection_e(a1: &EPoint, a2: &EPoint, b1: &EPoint, b2: &EPoint) -> SegIntersection {
    let o = EPoint::orient2d;
    let d1 = o(b1, b2, a1);
    let d2 = o(b1, b2, a2);
    let d3 = o(a1, a2, b1);
    let d4 = o(a1, a2, b2);
    let straddle = |x: Orientation, y: Orientation| {
        x != Orientation::Collinear && y != Orientation::Collinear && x != y
    };
    if straddle(d1, d2) && straddle(d3, d4) {
        return SegIntersection::Point(line_cross(a1, a2, b1, b2));
    }
    if d1 == Orientation::Collinear
        && d2 == Orientation::Collinear
        && d3 == Orientation::Collinear
        && d4 == Orientation::Collinear
    {
        // Collinear overlap: [max(los), min(his)].
        let (alo, ahi) = order_e(a1.clone(), a2.clone());
        let (blo, bhi) = order_e(b1.clone(), b2.clone());
        let lo = if compare_xy_e(&alo, &blo) == Ordering::Less { blo } else { alo };
        let hi = if compare_xy_e(&ahi, &bhi) == Ordering::Less { ahi } else { bhi };
        return match compare_xy_e(&lo, &hi) {
            Ordering::Less => SegIntersection::Overlap(lo, hi),
            Ordering::Equal => SegIntersection::Point(lo),
            Ordering::Greater => SegIntersection::None,
        };
    }
    // Endpoint incidence.
    if d1 == Orientation::Collinear && in_bbox_e(a1, b1, b2) {
        return SegIntersection::Point(a1.clone());
    }
    if d2 == Orientation::Collinear && in_bbox_e(a2, b1, b2) {
        return SegIntersection::Point(a2.clone());
    }
    if d3 == Orientation::Collinear && in_bbox_e(b1, a1, a2) {
        return SegIntersection::Point(b1.clone());
    }
    if d4 == Orientation::Collinear && in_bbox_e(b2, a1, a2) {
        return SegIntersection::Point(b2.clone());
    }
    SegIntersection::None
}

fn order_e(p: EPoint, q: EPoint) -> (EPoint, EPoint) {
    if compare_xy_e(&p, &q) == Ordering::Greater {
        (q, p)
    } else {
        (p, q)
    }
}

/// Compare x-coordinates of two exact homogeneous points. Used here and by the
/// sweep (M4) for event ordering.
pub(crate) fn cmp_x(a: &EPoint, b: &EPoint) -> Ordering {
    (&a.x * &b.w).cmp(&(&b.x * &a.w))
}
/// Compare y-coordinates of two exact homogeneous points.
pub(crate) fn cmp_y(a: &EPoint, b: &EPoint) -> Ordering {
    (&a.y * &b.w).cmp(&(&b.y * &a.w))
}

/// Exact orientation with a mix of input and computed exact points (oracle/tests).
#[allow(dead_code)]
pub fn orient2d_exact(p: &EPoint, q: &EPoint, r: &EPoint) -> Orientation {
    EPoint::orient2d(p, q, r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Orientation::*;
    use crate::rng::SplitMix64;

    fn p(x: f64, y: f64) -> Point<f64> {
        Point::new(x, y)
    }
    fn pi(x: i64, y: i64) -> Point<i64> {
        Point::new(x, y)
    }

    #[test]
    fn orient2d_known() {
        assert_eq!(orient2d(&p(0.0, 0.0), &p(1.0, 0.0), &p(0.0, 1.0)), Ccw);
        assert_eq!(orient2d(&p(0.0, 0.0), &p(0.0, 1.0), &p(1.0, 0.0)), Cw);
        assert_eq!(orient2d(&p(0.0, 0.0), &p(1.0, 1.0), &p(2.0, 2.0)), Collinear);
    }

    #[test]
    fn orient2d_filter_matches_exact_random() {
        // Every filtered result must equal the direct exact result.
        let mut rng = SplitMix64::new(2024);
        for _ in 0..500_000 {
            let a = p(rng.next_f64() * 100.0, rng.next_f64() * 100.0);
            let b = p(rng.next_f64() * 100.0, rng.next_f64() * 100.0);
            let c = p(rng.next_f64() * 100.0, rng.next_f64() * 100.0);
            let filtered = orient2d(&a, &b, &c);
            let exact = EPoint::orient2d(
                &EPoint::from_point(&a),
                &EPoint::from_point(&b),
                &EPoint::from_point(&c),
            );
            assert_eq!(filtered, exact);
        }
    }

    #[test]
    fn orient2d_near_collinear_integer_is_exact() {
        // Points almost-but-not-quite collinear; float would be unreliable.
        // (0,0), (1000000,1), (2000000,2) — exactly collinear.
        assert_eq!(orient2d(&pi(0, 0), &pi(1_000_000, 1), &pi(2_000_000, 2)), Collinear);
        // Perturb the last point by 1 unit → not collinear, sign decided exactly.
        assert_eq!(orient2d(&pi(0, 0), &pi(1_000_000, 1), &pi(2_000_000, 3)), Ccw);
        assert_eq!(orient2d(&pi(0, 0), &pi(1_000_000, 1), &pi(2_000_000, 1)), Cw);
    }

    #[test]
    fn proper_crossing_point_is_exactly_on_both_lines() {
        let mut rng = SplitMix64::new(99);
        let mut proper = 0;
        for _ in 0..100_000 {
            let a1 = pi(rng.range_i64(-1000, 1000), rng.range_i64(-1000, 1000));
            let a2 = pi(rng.range_i64(-1000, 1000), rng.range_i64(-1000, 1000));
            let b1 = pi(rng.range_i64(-1000, 1000), rng.range_i64(-1000, 1000));
            let b2 = pi(rng.range_i64(-1000, 1000), rng.range_i64(-1000, 1000));
            if let SegIntersection::Point(x) = segment_intersection(&a1, &a2, &b1, &b2) {
                // Only check proper crossings (interior); endpoint touches also fine.
                let e = |pt: &Point<i64>| EPoint::from_point(pt);
                // X lies exactly on line A and line B.
                assert_eq!(orient2d_exact(&e(&a1), &e(&a2), &x), Collinear);
                assert_eq!(orient2d_exact(&e(&b1), &e(&b2), &x), Collinear);
                // X within both bounding boxes.
                assert!(in_bbox(&x, &a1, &a2));
                assert!(in_bbox(&x, &b1, &b2));
                proper += 1;
            }
        }
        assert!(proper > 100, "expected some crossings, got {proper}");
    }

    #[test]
    fn crossing_point_matches_f64_reference() {
        // Unit X: segments (0,0)-(4,4) and (0,4)-(4,0) cross at (2,2).
        let x = segment_intersection(&p(0.0, 0.0), &p(4.0, 4.0), &p(0.0, 4.0), &p(4.0, 0.0));
        match x {
            SegIntersection::Point(e) => {
                let (fx, fy) = e.to_f64();
                assert!((fx - 2.0).abs() < 1e-12 && (fy - 2.0).abs() < 1e-12);
            }
            _ => panic!("expected a crossing point"),
        }
    }

    #[test]
    fn parallel_and_disjoint() {
        // Parallel, no intersection.
        assert!(matches!(
            segment_intersection(&p(0.0, 0.0), &p(1.0, 0.0), &p(0.0, 1.0), &p(1.0, 1.0)),
            SegIntersection::None
        ));
        // Far apart.
        assert!(matches!(
            segment_intersection(&p(0.0, 0.0), &p(1.0, 0.0), &p(5.0, 5.0), &p(6.0, 6.0)),
            SegIntersection::None
        ));
    }

    #[test]
    fn collinear_overlap_cases() {
        // Overlapping collinear segments [0,3] and [2,5] on the x-axis → [2,3].
        match segment_intersection(&p(0.0, 0.0), &p(3.0, 0.0), &p(2.0, 0.0), &p(5.0, 0.0)) {
            SegIntersection::Overlap(lo, hi) => {
                assert!((lo.to_f64().0 - 2.0).abs() < 1e-12);
                assert!((hi.to_f64().0 - 3.0).abs() < 1e-12);
            }
            other => panic!("expected overlap, got {other:?}"),
        }
        // Touch at a single shared endpoint [0,2] and [2,4] → point (2,0).
        match segment_intersection(&p(0.0, 0.0), &p(2.0, 0.0), &p(2.0, 0.0), &p(4.0, 0.0)) {
            SegIntersection::Point(e) => assert!((e.to_f64().0 - 2.0).abs() < 1e-12),
            other => panic!("expected touch point, got {other:?}"),
        }
        // Disjoint on the same line [0,1] and [3,4] → none.
        assert!(matches!(
            segment_intersection(&p(0.0, 0.0), &p(1.0, 0.0), &p(3.0, 0.0), &p(4.0, 0.0)),
            SegIntersection::None
        ));
    }

    #[test]
    fn endpoint_touch_t_junction() {
        // T-junction: b1=(2,0) lies on segment a=(0,0)-(4,0); b=(2,0)-(2,3).
        match segment_intersection(&p(0.0, 0.0), &p(4.0, 0.0), &p(2.0, 0.0), &p(2.0, 3.0)) {
            SegIntersection::Point(e) => {
                let (fx, fy) = e.to_f64();
                assert!((fx - 2.0).abs() < 1e-12 && fy.abs() < 1e-12);
            }
            other => panic!("expected touch, got {other:?}"),
        }
    }
}
