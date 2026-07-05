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
use crate::oneroot::{compare_cross, OneRoot};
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
pub(crate) struct ArcPoint {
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

    /// Sign of `(x/w − cx)² + (y/w − cy)² − r²`: `Greater` = outside the circle,
    /// `Less` = inside, `Equal` = on it. A single one-root sign (P may be a
    /// one-root point; the circle is rational), so it never nests radicals — the
    /// building block of `side_of_arc` and the sweep status ordering.
    pub fn side_of_circle(&self, c: &Circle) -> Ordering {
        // sign((x − cx·w)² + (y − cy·w)² − r²·w²)
        let dx = self.x.sub(&OneRoot::rational(&c.cx * &self.w));
        let dy = self.y.sub(&OneRoot::rational(&c.cy * &self.w));
        let lhs = dx.mul(&dx).add(&dy.mul(&dy));
        let r2w2 = OneRoot::rational(&(&c.r2 * &self.w) * &self.w);
        lhs.sub(&r2w2).sign()
    }

    /// Is this point exactly on the given circle?
    pub fn on_circle(&self, c: &Circle) -> bool {
        self.side_of_circle(c) == Ordering::Equal
    }

    /// Exact comparison of x-coordinates, valid **across different extensions**
    /// (points from different circle pairs): `a.x/a.w ⋛ b.x/b.w`.
    pub fn compare_x(a: &ArcPoint, b: &ArcPoint) -> Ordering {
        // a.x·b.w − b.x·a.w, each a one-root number (possibly different √):
        //   (a.p·b.w − b.p·a.w) + (a.q·b.w)√s_a − (b.q·a.w)√s_b
        compare_cross(
            &(&(&a.x.p * &b.w) - &(&b.x.p * &a.w)),
            &(&a.x.q * &b.w),
            &a.x.s,
            &(&b.x.q * &a.w),
            &b.x.s,
        )
    }

    /// Exact comparison of y-coordinates across extensions.
    pub fn compare_y(a: &ArcPoint, b: &ArcPoint) -> Ordering {
        compare_cross(
            &(&(&a.y.p * &b.w) - &(&b.y.p * &a.w)),
            &(&a.y.q * &b.w),
            &a.y.s,
            &(&b.y.q * &a.w),
            &b.y.s,
        )
    }

    /// Exact lexicographic (x then y) comparison across extensions — the event
    /// ordering for the arc sweep.
    #[allow(dead_code)]
    pub fn compare_xy(a: &ArcPoint, b: &ArcPoint) -> Ordering {
        match Self::compare_x(a, b) {
            Ordering::Equal => Self::compare_y(a, b),
            other => other,
        }
    }

    /// Lossy affine `f64` view (debug/tests).
    pub fn to_f64(&self) -> (f64, f64) {
        let w = self.w.to_f64();
        (self.x.to_f64() / w, self.y.to_f64() / w)
    }

    fn w_or(&self) -> OneRoot {
        OneRoot::rational(self.w.clone())
    }

    /// Orientation of `(p, q, r)` as the sign of the 3×3 homogeneous
    /// determinant, exact. Valid when the three points share a compatible
    /// one-root extension (e.g. at most one is a one-root point, the case that
    /// arises in arc-containment and `side_of_arc`).
    pub fn orient2d(p: &ArcPoint, q: &ArcPoint, r: &ArcPoint) -> Ordering {
        let (pw, qw, rw) = (p.w_or(), q.w_or(), r.w_or());
        // x_p·(y_q·w_r − w_q·y_r) − y_p·(x_q·w_r − w_q·x_r) + w_p·(x_q·y_r − y_q·x_r)
        let t1 = p.x.mul(&q.y.mul(&rw).sub(&qw.mul(&r.y)));
        let t2 = p.y.mul(&q.x.mul(&rw).sub(&qw.mul(&r.x)));
        let t3 = pw.mul(&q.x.mul(&r.y).sub(&q.y.mul(&r.x)));
        t1.sub(&t2).add(&t3).sign()
    }
}

/// Result of intersecting two circles (or a line and a circle).
// The point-carrying variants are larger than the empty ones; this enum is a
// short-lived return value, so we keep the ergonomic (unboxed) form.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug)]
pub(crate) enum CircleIntersection {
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
pub(crate) fn circle_circle(c0: &Circle, c1: &Circle) -> CircleIntersection {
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
            CircleIntersection::Same
        } else {
            CircleIntersection::None
        };
    }
    line_circle(&a, &b, &k, c0)
}

/// Intersect the line `A·x + B·y + K = 0` with a circle, exactly.
pub(crate) fn line_circle(a: &Exact, b: &Exact, k: &Exact, c: &Circle) -> CircleIntersection {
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
        Ordering::Less => CircleIntersection::None,
        Ordering::Equal => CircleIntersection::Tangent(ArcPoint {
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
            CircleIntersection::Two(p_plus, p_minus)
        }
    }
}

/// A circular arc on a rational circle, from `start` to `end` (both exact points
/// on the circle), traversed counter-clockwise if `ccw`, else clockwise.
#[derive(Clone, Debug)]
pub struct Arc {
    pub circle: Circle,
    pub start: EPoint,
    pub end: EPoint,
    pub ccw: bool,
}

impl Arc {
    /// Build an arc from affine endpoints and a rational center (radius² derived
    /// from `start`). Both endpoints must be affine (`w = 1`); `end` must lie on
    /// the same circle.
    pub fn from_center(start: EPoint, end: EPoint, cx: Exact, cy: Exact, ccw: bool) -> Self {
        debug_assert_eq!(start.w, Exact::one());
        debug_assert_eq!(end.w, Exact::one());
        let dx = &start.x - &cx;
        let dy = &start.y - &cy;
        let r2 = &(&dx * &dx) + &(&dy * &dy);
        let circle = Circle::new(cx, cy, r2);
        debug_assert!(
            ArcPoint::from_epoint(&end).on_circle(&circle),
            "arc endpoints must be on the same circle"
        );
        Arc { circle, start, end, ccw }
    }

    fn center_point(&self) -> ArcPoint {
        ArcPoint::from_epoint(&EPoint::affine(self.circle.cx.clone(), self.circle.cy.clone()))
    }

    /// Does point `p` (assumed to lie on this arc's circle) fall within the arc's
    /// angular span? Uses orientation predicates about the center — no `atan2`.
    /// Endpoints count as contained.
    pub(crate) fn contains(&self, p: &ArcPoint) -> bool {
        let c = self.center_point();
        let s = ArcPoint::from_epoint(&self.start);
        let e = ArcPoint::from_epoint(&self.end);
        // A clockwise arc S→E is the counter-clockwise arc E→S.
        let (s, e) = if self.ccw { (s, e) } else { (e, s) };
        let ge = |o: Ordering| o != Ordering::Less; // CCW-ahead or collinear
        let cse = ArcPoint::orient2d(&c, &s, &e); // is E within 180° CCW of S?
        let csp = ArcPoint::orient2d(&c, &s, p);
        let cpe = ArcPoint::orient2d(&c, p, &e);
        if cse != Ordering::Less {
            // Minor arc (≤ 180°): P must be CCW-ahead of S and behind E.
            ge(csp) && ge(cpe)
        } else {
            // Major arc (> 180°): P is in unless it lies in the complementary gap.
            ge(csp) || ge(cpe)
        }
    }
}

impl Arc {
    /// Signed count of crossings of the rightward horizontal ray from `(px, py)`
    /// with this directed arc — the arc's contribution to the winding number
    /// (matching the line-segment convention: an upward crossing is `+1`). Exact.
    ///
    /// Contract: the ray must not pass through a vertex, i.e. `py` differs from
    /// every arc endpoint's y (the standard point-in-region oracle contract; a
    /// generic sample point satisfies it — otherwise a vertex shared by two arcs
    /// would be double-counted). Robust ray-through-vertex handling for arcs is
    /// deferred to the arc adversarial pass (A2).
    pub(crate) fn ray_winding(&self, px: &Exact, py: &Exact) -> i32 {
        // Ray line y = py  ⇒  0·x + 1·y − py = 0.
        let crossings = match line_circle(&Exact::zero(), &Exact::one(), &(-py.clone()), &self.circle)
        {
            CircleIntersection::None | CircleIntersection::Tangent(_) => return 0, // tangent grazes, no crossing
            CircleIntersection::Two(p, q) => [p, q],
            CircleIntersection::Same => return 0,
        };
        let mut wn = 0i32;
        for pc in &crossings {
            if !self.contains(pc) {
                continue;
            }
            // Strictly to the right: pc.x/pc.w > px ⇔ pc.x − px·pc.w > 0 (pc.w > 0).
            let right = pc.x.sub(&OneRoot::rational(px * &pc.w)).sign();
            if right != Ordering::Greater {
                continue;
            }
            // Traversal direction's vertical sign at pc: for a CCW arc the arc
            // goes up where pc.x > cx; reversed for CW.
            let ud = pc.x.sub(&OneRoot::rational(&self.circle.cx * &pc.w)).sign();
            let up = if self.ccw { ud } else { ud.reverse() };
            match up {
                Ordering::Greater => wn += 1,
                Ordering::Less => wn -= 1,
                Ordering::Equal => {} // top/bottom tangent point — grazing
            }
        }
        wn
    }
}

/// Which branch of the circle an x-monotone arc piece lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Branch {
    /// Top of the circle (`y ≥ cy`).
    Upper,
    /// Bottom of the circle (`y ≤ cy`).
    Lower,
}

/// An x-monotone arc piece (single-valued in x): a portion of one branch of a
/// circle. Endpoints are one-root points (they may be the circle's leftmost /
/// rightmost extrema, which are irrational).
#[derive(Clone, Debug)]
pub(crate) struct MonoArc {
    pub circle: Circle,
    pub start: ArcPoint,
    pub end: ArcPoint,
    pub branch: Branch,
    /// Original traversal direction of the parent arc (for winding).
    pub ccw: bool,
}

/// Exact equality of two arc points (compatible extensions).
fn ap_eq(a: &ArcPoint, b: &ArcPoint) -> bool {
    a.x.mul(&OneRoot::rational(b.w.clone()))
        .compare(&b.x.mul(&OneRoot::rational(a.w.clone())))
        == Ordering::Equal
        && a.y.mul(&OneRoot::rational(b.w.clone()))
            .compare(&b.y.mul(&OneRoot::rational(a.w.clone())))
            == Ordering::Equal
}

/// Is `p` within the CCW span from `s` to `e` about center `c` (endpoints
/// included)? All points may be one-root (in a compatible extension).
fn in_ccw_span(c: &ArcPoint, s: &ArcPoint, e: &ArcPoint, p: &ArcPoint) -> bool {
    let ge = |o: Ordering| o != Ordering::Less;
    let cse = ArcPoint::orient2d(c, s, e);
    let csp = ArcPoint::orient2d(c, s, p);
    let cpe = ArcPoint::orient2d(c, p, e);
    if cse != Ordering::Less {
        ge(csp) && ge(cpe)
    } else {
        ge(csp) || ge(cpe)
    }
}

impl Arc {
    fn extrema(&self) -> (ArcPoint, ArcPoint) {
        let (cx, cy, r2) = (&self.circle.cx, &self.circle.cy, &self.circle.r2);
        let one = Exact::one();
        // Leftmost (cx − √r2, cy) and rightmost (cx + √r2, cy).
        let l = ArcPoint {
            x: OneRoot::new(cx.clone(), -one.clone(), r2.clone()),
            y: OneRoot::rational(cy.clone()),
            w: one.clone(),
        };
        let r = ArcPoint {
            x: OneRoot::new(cx.clone(), one.clone(), r2.clone()),
            y: OneRoot::rational(cy.clone()),
            w: one,
        };
        (l, r)
    }

    /// The branch (upper/lower) of the monotone piece with endpoints `a`, `b`.
    fn branch_of(&self, a: &ArcPoint, b: &ArcPoint) -> Branch {
        let cy = &self.circle.cy;
        let side = |p: &ArcPoint| p.y.sub(&OneRoot::rational(cy * &p.w)).sign();
        let sa = side(a);
        let sb = side(b);
        if sa == Ordering::Greater || sb == Ordering::Greater {
            Branch::Upper
        } else if sa == Ordering::Less || sb == Ordering::Less {
            Branch::Lower
        } else {
            // Both endpoints are extrema (full semicircle): test the top point.
            let (cx, r2) = (&self.circle.cx, &self.circle.r2);
            let top = ArcPoint {
                x: OneRoot::rational(cx.clone()),
                y: OneRoot::new(cy.clone(), Exact::one(), r2.clone()),
                w: Exact::one(),
            };
            let c = self.center_point();
            let (s, e) = if self.ccw { (a.clone(), b.clone()) } else { (b.clone(), a.clone()) };
            if in_ccw_span(&c, &s, &e, &top) {
                Branch::Upper
            } else {
                Branch::Lower
            }
        }
    }

    /// Split this arc at its x-extrema into x-monotone pieces (0, 1, or 2 splits),
    /// preserving traversal order. Each piece lies entirely on one branch.
    pub(crate) fn x_monotone_pieces(&self) -> Vec<MonoArc> {
        let c = self.center_point();
        let s = ArcPoint::from_epoint(&self.start);
        let e = ArcPoint::from_epoint(&self.end);
        let (l, r) = self.extrema();

        // Interior extrema (strictly inside the span).
        let mut interior: Vec<ArcPoint> = Vec::new();
        for ext in [&l, &r] {
            if self.contains(ext) && !ap_eq(ext, &s) && !ap_eq(ext, &e) {
                interior.push(ext.clone());
            }
        }

        // Order interior extrema in CCW order from the CCW-start.
        let (s2, e2) = if self.ccw { (&s, &e) } else { (&e, &s) };
        if interior.len() == 2 && in_ccw_span(&c, s2, &interior[0], &interior[1]) {
            // interior[1] lies before interior[0] going CCW from s2 → swap.
            interior.swap(0, 1);
        }
        let _ = e2;

        // CCW-ordered point sequence, then reverse for CW traversal.
        let mut seq = vec![s2.clone()];
        seq.extend(interior);
        seq.push(e2.clone());
        if !self.ccw {
            seq.reverse();
        }

        seq.windows(2)
            .map(|w| MonoArc {
                circle: self.circle.clone(),
                start: w[0].clone(),
                end: w[1].clone(),
                branch: self.branch_of(&w[0], &w[1]),
                ccw: self.ccw,
            })
            .collect()
    }
}

impl MonoArc {
    /// Is point `p` above / on / below this x-monotone arc piece? `Greater` =
    /// above, `Less` = below, `Equal` = on. Assumes `p.x` lies within the
    /// piece's x-span. A single one-root sign (via `side_of_circle`), so it never
    /// nests radicals — this is `side_of_arc`, the sweep status comparator.
    #[allow(dead_code)]
    pub fn side_of_point(&self, p: &ArcPoint) -> Ordering {
        // Above the UPPER branch ⟺ outside the circle; above the LOWER branch ⟺
        // inside the circle.
        let d = p.side_of_circle(&self.circle);
        match self.branch {
            Branch::Upper => d,
            Branch::Lower => d.reverse(),
        }
    }

    /// The `(lo, hi)` endpoints of this piece ordered by x.
    pub fn x_range(&self) -> (&ArcPoint, &ArcPoint) {
        if ArcPoint::compare_x(&self.start, &self.end) == Ordering::Greater {
            (&self.end, &self.start)
        } else {
            (&self.start, &self.end)
        }
    }

    /// Signed rightward-ray winding contribution of this monotone piece at the
    /// rational point `(px, py)`. Unlike [`Arc::ray_winding`], this works with
    /// **one-root endpoints** (the span test is a cross-extension `compare_x`, not
    /// an angular `contains`) — the evaluator used throughout the arc boolean and
    /// its exact output. Contract: the ray must miss all vertices.
    pub(crate) fn ray_winding(&self, px: &Exact, py: &Exact) -> i32 {
        // This piece lies on one branch; a ray at `py` can only meet it if `py`
        // is on that branch's side of the center.
        let on_branch = match self.branch {
            Branch::Upper => py.cmp(&self.circle.cy) == Ordering::Greater,
            Branch::Lower => py.cmp(&self.circle.cy) == Ordering::Less,
        };
        if !on_branch {
            return 0;
        }
        let crossings = match line_circle(&Exact::zero(), &Exact::one(), &(-py.clone()), &self.circle)
        {
            CircleIntersection::None | CircleIntersection::Tangent(_) | CircleIntersection::Same => return 0,
            CircleIntersection::Two(a, b) => [a, b],
        };
        let (lo, hi) = self.x_range();
        let mut wn = 0i32;
        for pc in &crossings {
            // Within this piece's x-span?
            if ArcPoint::compare_x(pc, lo) == Ordering::Less
                || ArcPoint::compare_x(pc, hi) == Ordering::Greater
            {
                continue;
            }
            // Strictly to the right of the query.
            if pc.x.sub(&OneRoot::rational(px * &pc.w)).sign() != Ordering::Greater {
                continue;
            }
            // Traversal vertical sign: for a CCW arc the arc goes up where x > cx.
            let ud = pc.x.sub(&OneRoot::rational(&self.circle.cx * &pc.w)).sign();
            let up = if self.ccw { ud } else { ud.reverse() };
            match up {
                Ordering::Greater => wn += 1,
                Ordering::Less => wn -= 1,
                Ordering::Equal => {}
            }
        }
        wn
    }
}

/// Is arc point `c` (on the line through `p,q`) within the segment `p→q`?
#[allow(dead_code)]
fn on_segment_ap(c: &ArcPoint, p: &EPoint, q: &EPoint) -> bool {
    let pa = ArcPoint::from_epoint(p);
    let qa = ArcPoint::from_epoint(q);
    let within = |a: Ordering, b: Ordering| a == Ordering::Equal || b == Ordering::Equal || a != b;
    within(ArcPoint::compare_x(c, &pa), ArcPoint::compare_x(c, &qa))
        && within(ArcPoint::compare_y(c, &pa), ArcPoint::compare_y(c, &qa))
}

/// Intersect a line segment `p→q` with an arc: the points on both the segment
/// and the arc's span. `p, q` are affine (`w = 1`).
#[allow(dead_code)]
pub(crate) fn line_arc(p: &EPoint, q: &EPoint, arc: &Arc) -> Vec<ArcPoint> {
    // Line through p,q: A·x + B·y + K = 0 with A = p.y−q.y, B = q.x−p.x.
    let a = &p.y - &q.y;
    let b = &q.x - &p.x;
    let k = -(&(&a * &p.x) + &(&b * &p.y));
    let cands = match line_circle(&a, &b, &k, &arc.circle) {
        CircleIntersection::None | CircleIntersection::Same => Vec::new(),
        CircleIntersection::Tangent(pt) => vec![pt],
        CircleIntersection::Two(p1, p2) => vec![p1, p2],
    };
    cands
        .into_iter()
        .filter(|c| arc.contains(c) && on_segment_ap(c, p, q))
        .collect()
}

/// Intersect two arcs: the circle–circle intersection points that lie within
/// both arcs' angular spans. (Coincident circles are handled elsewhere.)
#[allow(dead_code)]
pub(crate) fn arc_arc(a0: &Arc, a1: &Arc) -> Vec<ArcPoint> {
    let mut out = Vec::new();
    let mut keep = |p: ArcPoint| {
        if a0.contains(&p) && a1.contains(&p) {
            out.push(p);
        }
    };
    match circle_circle(&a0.circle, &a1.circle) {
        CircleIntersection::None | CircleIntersection::Same => {}
        CircleIntersection::Tangent(p) => keep(p),
        CircleIntersection::Two(p, q) => {
            keep(p);
            keep(q);
        }
    }
    out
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
            CircleIntersection::Two(p, q) => {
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
            CircleIntersection::Tangent(p) => {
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
            CircleIntersection::None
        ));
        // Concentric, different radii → none.
        assert!(matches!(
            circle_circle(&circ(0, 0, 1), &circ(0, 0, 4)),
            CircleIntersection::None
        ));
        // Identical.
        assert!(matches!(
            circle_circle(&circ(3, 3, 9), &circ(3, 3, 9)),
            CircleIntersection::Same
        ));
        // One inside the other, no touch.
        assert!(matches!(
            circle_circle(&circ(0, 0, 100), &circ(1, 0, 1)),
            CircleIntersection::None
        ));
    }

    #[test]
    fn line_through_circle() {
        // Horizontal line y = 0 (0·x + 1·y + 0 = 0) through unit circle at origin
        // → (±1, 0).
        match line_circle(&e(0), &e(1), &e(0), &circ(0, 0, 1)) {
            CircleIntersection::Two(p, q) => {
                assert!(p.on_circle(&circ(0, 0, 1)) && q.on_circle(&circ(0, 0, 1)));
                let xs = [p.to_f64().0, q.to_f64().0];
                assert!(xs.iter().any(|&x| (x - 1.0).abs() < 1e-12));
                assert!(xs.iter().any(|&x| (x + 1.0).abs() < 1e-12));
            }
            other => panic!("expected two, got {other:?}"),
        }
        // Tangent line y = 1 (0·x + 1·y − 1 = 0) touches unit circle at (0,1).
        match line_circle(&e(0), &e(1), &e(-1), &circ(0, 0, 1)) {
            CircleIntersection::Tangent(p) => assert_eq!(p.to_f64(), (0.0, 1.0)),
            other => panic!("expected tangent, got {other:?}"),
        }
        // Line y = 2 misses the unit circle.
        assert!(matches!(
            line_circle(&e(0), &e(1), &e(-2), &circ(0, 0, 1)),
            CircleIntersection::None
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
    fn side_of_circle_signs() {
        let c = circ(0, 0, 4); // radius 2
        let inside = ArcPoint::from_epoint(&EPoint::affine(e(1), e(0)));
        let on = ArcPoint::from_epoint(&EPoint::affine(e(2), e(0)));
        let outside = ArcPoint::from_epoint(&EPoint::affine(e(3), e(0)));
        assert_eq!(inside.side_of_circle(&c), Ordering::Less);
        assert_eq!(on.side_of_circle(&c), Ordering::Equal);
        assert_eq!(outside.side_of_circle(&c), Ordering::Greater);
        // A one-root point: intersection of two circles lies exactly on both
        // (side == Equal) and is strictly inside a larger enclosing circle.
        if let CircleIntersection::Two(p, _) = circle_circle(&circ(0, 0, 4), &circ(3, 0, 4)) {
            assert_eq!(p.side_of_circle(&circ(0, 0, 4)), Ordering::Equal);
            assert_eq!(p.side_of_circle(&circ(0, 0, 100)), Ordering::Less); // inside big circle
        }
    }

    fn pt(x: i64, y: i64) -> EPoint {
        EPoint::affine(e(x), e(y))
    }

    #[test]
    fn upper_semicircle_containment() {
        // Unit circle at origin, upper semicircle: CCW from (1,0) to (-1,0).
        let arc = Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), true);
        // A point on the upper arc, (1/2, √3/2), is contained; the lower one isn't.
        if let CircleIntersection::Two(p, q) = circle_circle(&circ(0, 0, 1), &circ(1, 0, 1)) {
            // One of p,q is upper (y>0), the other lower.
            let (up, lo) = if p.to_f64().1 > 0.0 { (p, q) } else { (q, p) };
            assert!(arc.contains(&up), "upper point on upper semicircle");
            assert!(!arc.contains(&lo), "lower point not on upper semicircle");
        } else {
            panic!("expected two");
        }
        // The clockwise version is the lower semicircle: containment flips.
        let lower = Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), false);
        if let CircleIntersection::Two(p, q) = circle_circle(&circ(0, 0, 1), &circ(1, 0, 1)) {
            let (up, lo) = if p.to_f64().1 > 0.0 { (p, q) } else { (q, p) };
            assert!(!lower.contains(&up));
            assert!(lower.contains(&lo));
        }
    }

    #[test]
    fn arc_arc_intersection_filters_by_span() {
        // Upper semicircles of unit circles at (0,0) and (1,0) cross once,
        // at the upper circle–circle intersection (1/2, √3/2).
        let a0 = Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), true);
        let a1 = Arc::from_center(pt(2, 0), pt(0, 0), e(1), e(0), true);
        let x = arc_arc(&a0, &a1);
        assert_eq!(x.len(), 1, "one upper crossing");
        let (px, py) = x[0].to_f64();
        assert!((px - 0.5).abs() < 1e-12 && py > 0.0);
        assert!(x[0].on_circle(&a0.circle) && x[0].on_circle(&a1.circle));
        assert!(a0.contains(&x[0]) && a1.contains(&x[0]));

        // Full circles (as two semicircle arcs) — upper × lower gives the other point.
        let a1_lower = Arc::from_center(pt(2, 0), pt(0, 0), e(1), e(0), false);
        let x2 = arc_arc(&a0, &a1_lower);
        // Upper of a0 ∩ lower of a1: the point must be upper (on a0) AND on a1's
        // lower arc — geometrically empty here (the two crossings are mirror).
        // The upper crossing is on a0 (upper) but not a1_lower; the lower crossing
        // is not on a0. So no shared point.
        assert_eq!(x2.len(), 0);
    }

    /// Winding number of a unit disk (built from two CCW semicircle arcs) at an
    /// exact query point.
    fn disk_winding(cx: i64, cy: i64, r: i64, px: (i64, i64), py: (i64, i64)) -> i32 {
        // Disk boundary CCW: upper arc (r,0)->(-r,0), lower arc (-r,0)->(r,0),
        // both CCW about the center, offset to (cx,cy).
        let right = pt(cx + r, cy);
        let left = pt(cx - r, cy);
        let upper = Arc::from_center(right.clone(), left.clone(), e(cx), e(cy), true);
        let lower = Arc::from_center(left, right, e(cx), e(cy), true);
        // Query coordinates as exact fractions px.0/px.1, py.0/py.1 → scale to a
        // common form the ray uses (Exact supports only dyadic; use halves).
        let qx = frac(px);
        let qy = frac(py);
        upper.ray_winding(&qx, &qy) + lower.ray_winding(&qx, &qy)
    }

    fn frac((n, d): (i64, i64)) -> Exact {
        // n/d with d a power of two (dyadic) — the tests use halves/quarters.
        assert!(d == 1 || d == 2 || d == 4);
        // n/d = n · 2^-log2(d)
        let e = match d {
            1 => 0,
            2 => -1,
            4 => -2,
            _ => unreachable!(),
        };
        Exact::new(crate::int::BigInt::from_i64(n), e)
    }

    #[test]
    fn disk_point_in_region() {
        // Inside the unit disk at origin.
        assert_eq!(disk_winding(0, 0, 1, (0, 1), (3, 4)), 1); // (0, 0.75) inside
        assert_eq!(disk_winding(0, 0, 1, (1, 4), (1, 4)), 1); // (0.25, 0.25) inside
        // Outside.
        assert_eq!(disk_winding(0, 0, 1, (2, 1), (3, 4)), 0); // (2, 0.75) outside
        assert_eq!(disk_winding(0, 0, 1, (3, 4), (3, 4)), 0); // (0.75,0.75): dist²=1.125>1
        // A bigger disk, offset. Query y avoids cy=5 (the arc-junction line).
        assert_eq!(disk_winding(5, 5, 3, (5, 1), (6, 1)), 1); // (5,6) inside
        assert_eq!(disk_winding(5, 5, 3, (1, 1), (1, 1)), 0); // (1,1) far → outside
    }

    #[test]
    fn x_monotone_subdivision() {
        // Quarter arc (1,0)→(0,1) CCW on the unit circle: already monotone (upper).
        let q = Arc::from_center(pt(1, 0), pt(0, 1), e(0), e(0), true);
        let pieces = q.x_monotone_pieces();
        assert_eq!(pieces.len(), 1);
        assert_eq!(pieces[0].branch, Branch::Upper);

        // Upper semicircle (1,0)→(-1,0) CCW: one monotone piece, upper.
        let semi = Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), true);
        let sp = semi.x_monotone_pieces();
        assert_eq!(sp.len(), 1);
        assert_eq!(sp[0].branch, Branch::Upper);

        // 3/4 arc (1,0) CCW to (0,-1): passes the leftmost extremum → 2 pieces
        // (upper over the top to (-1,0), then lower down to (0,-1)).
        let tq = Arc::from_center(pt(1, 0), pt(0, -1), e(0), e(0), true);
        let tp = tq.x_monotone_pieces();
        assert_eq!(tp.len(), 2);
        assert_eq!(tp[0].branch, Branch::Upper);
        assert_eq!(tp[1].branch, Branch::Lower);
        // First piece ends at the leftmost extremum (-1, 0).
        let (ex, ey) = tp[0].end.to_f64();
        assert!((ex + 1.0).abs() < 1e-12 && ey.abs() < 1e-12);

        // Lower semicircle via CW traversal (1,0)→(-1,0): one piece, lower.
        let low = Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), false);
        let lp = low.x_monotone_pieces();
        assert_eq!(lp.len(), 1);
        assert_eq!(lp[0].branch, Branch::Lower);

        // Nearly-full arc (1,0) CCW to (2,1) offset circle center (1,0):
        // start at rightmost extremum, sweeps past top and leftmost → 2 pieces.
        // (Uses a rational-radius circle: center (1,0), through (2,1) → r²=2.)
        let big = Arc::from_center(pt(2, 1), pt(0, 1), e(1), e(0), true);
        // (2,1) and (0,1): on circle center (1,0), r²=2. CCW small arc over the top.
        let bp = big.x_monotone_pieces();
        // Passes the top but not an x-extremum between (2,1) and (0,1)?
        // Leftmost is (1-√2, 0), rightmost (1+√2, 0); neither between (2,1),(0,1)
        // going CCW over the top → single monotone upper piece.
        assert_eq!(bp.len(), 1);
        assert_eq!(bp[0].branch, Branch::Upper);
    }

    #[test]
    fn cross_extension_point_compare() {
        // Intersection points from two different circle pairs live in different
        // √-extensions; compare_xy must order them exactly.
        // Pair 1: circles (0,0)r²=4 and (3,0)r²=4 → x = 3/2 (rational), y = ±√(...).
        // Pair 2: circles (0,0)r²=1 and (1,0)r²=1 → x = 1/2, y = ±√3/2.
        let p1 = match circle_circle(&circ(0, 0, 4), &circ(3, 0, 4)) {
            CircleIntersection::Two(a, _) => a,
            _ => panic!(),
        };
        let p2 = match circle_circle(&circ(0, 0, 1), &circ(1, 0, 1)) {
            CircleIntersection::Two(a, _) => a,
            _ => panic!(),
        };
        // p1.x = 1.5, p2.x = 0.5 → p1 > p2 in x.
        assert_eq!(ArcPoint::compare_x(&p1, &p2), Ordering::Greater);
        assert_eq!(ArcPoint::compare_x(&p2, &p1), Ordering::Less);
        // A point compares equal to itself across the (same) extension.
        assert_eq!(ArcPoint::compare_xy(&p1, &p1.clone()), Ordering::Equal);
    }

    #[test]
    fn side_of_arc_signs() {
        // Upper unit semicircle: a point above is outside, below is inside.
        let upper = &Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), true).x_monotone_pieces()[0];
        let above = ArcPoint::from_epoint(&EPoint::affine(e(0), e(2)));
        let below = ArcPoint::from_epoint(&EPoint::affine(e(0), e(0)));
        let on = ArcPoint::from_epoint(&EPoint::affine(e(0), e(1)));
        assert_eq!(upper.side_of_point(&above), Ordering::Greater);
        assert_eq!(upper.side_of_point(&below), Ordering::Less);
        assert_eq!(upper.side_of_point(&on), Ordering::Equal);
        // Lower semicircle: signs relative to the arc flip.
        let lower = &Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), false).x_monotone_pieces()[0];
        let below_lo = ArcPoint::from_epoint(&EPoint::affine(e(0), e(-2)));
        let above_lo = ArcPoint::from_epoint(&EPoint::affine(e(0), e(0)));
        assert_eq!(lower.side_of_point(&below_lo), Ordering::Less);
        assert_eq!(lower.side_of_point(&above_lo), Ordering::Greater);
    }

    #[test]
    fn line_arc_intersection() {
        // Horizontal segment y=1/2 across the upper unit semicircle crosses at
        // (±√(3)/2, 1/2).
        let arc = Arc::from_center(pt(1, 0), pt(-1, 0), e(0), e(0), true);
        let p = EPoint::affine(e(-2), Exact::from_f64(0.5));
        let q = EPoint::affine(e(2), Exact::from_f64(0.5));
        let xs = line_arc(&p, &q, &arc);
        assert_eq!(xs.len(), 2);
        for x in &xs {
            assert!(x.on_circle(&arc.circle));
            assert!(arc.contains(x));
            assert!((x.to_f64().1 - 0.5).abs() < 1e-12);
        }
        // A segment entirely below the upper semicircle (y = −1/2) misses it.
        let p2 = EPoint::affine(e(-2), Exact::from_f64(-0.5));
        let q2 = EPoint::affine(e(2), Exact::from_f64(-0.5));
        assert_eq!(line_arc(&p2, &q2, &arc).len(), 0);
        // A short segment that only reaches partway: (0,0)→(0,2) crosses the
        // upper arc once, at the top (0,1).
        let v0 = EPoint::affine(e(0), e(0));
        let v1 = EPoint::affine(e(0), e(2));
        let vx = line_arc(&v0, &v1, &arc);
        assert_eq!(vx.len(), 1);
        assert_eq!(vx[0].to_f64(), (0.0, 1.0));
    }

    #[test]
    fn irrational_intersection_is_exactly_on_circle() {
        // Two circles whose intersection coordinates are genuinely irrational;
        // the exact on_circle test must still be exact (== 0).
        let c0 = circ(0, 0, 4); // radius 2
        let c1 = circ(3, 0, 4);
        if let CircleIntersection::Two(p, q) = circle_circle(&c0, &c1) {
            for pt in [&p, &q] {
                assert!(pt.on_circle(&c0), "exactly on c0");
                assert!(pt.on_circle(&c1), "exactly on c1");
            }
        } else {
            panic!("expected two intersection points");
        }
    }
}

