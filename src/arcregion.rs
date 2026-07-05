//! Mixed line/arc regions and exact point-in-region (milestone M11).
//!
//! An [`ArcRegion`] is a set of contours whose edges are line segments or
//! circular arcs (on rational circles). Its [`ArcRegion::contains_point`] test is
//! the exact non-zero winding rule, composing the line-segment ray winding with
//! the arc ray winding — the same convention, so mixed boundaries just add up.
//!
//! This is the exact point-in-region needed to classify atomic edges and to act
//! as the membership oracle once arcs flow through the boolean pipeline.

use crate::arc::Arc;
use crate::arcboolean::{self, ExactArcRegion};
use crate::boolean::Op;
use crate::exact::Exact;
use crate::geom::{EPoint, Orientation};
use crate::predicates::cmp_y;
use core::cmp::Ordering;

/// One boundary edge of an arc region.
#[derive(Clone, Debug)]
pub enum Edge {
    /// A straight segment `p → q`.
    Line { p: EPoint, q: EPoint },
    /// A circular arc.
    Arc(Arc),
}

/// A region whose boundary edges are lines or arcs. Contours are oriented
/// CCW = solid, CW = hole (non-zero winding), like [`Region`](crate::region::Region).
#[derive(Clone, Debug, Default)]
pub struct ArcRegion {
    /// Each contour is a closed cycle of edges.
    pub contours: Vec<Vec<Edge>>,
}

impl ArcRegion {
    pub fn new() -> Self {
        ArcRegion { contours: Vec::new() }
    }

    /// A full circle as a single contour of two semicircle arcs, oriented CCW
    /// (solid) or CW (hole). `r` is the (integer-friendly) radius.
    pub(crate) fn circle_contour(cx: &Exact, cy: &Exact, r: &Exact, ccw: bool) -> Vec<Edge> {
        let right = EPoint::affine(cx + r, cy.clone());
        let left = EPoint::affine(cx - r, cy.clone());
        vec![
            Edge::Arc(Arc::from_center(right.clone(), left.clone(), cx.clone(), cy.clone(), ccw)),
            Edge::Arc(Arc::from_center(left, right, cx.clone(), cy.clone(), ccw)),
        ]
    }

    /// A solid disk (CCW) of radius `r` centered at `(cx, cy)`.
    pub fn disk(cx: impl Into<Exact>, cy: impl Into<Exact>, r: impl Into<Exact>) -> Self {
        let mut a = ArcRegion::new();
        a.push_disk(cx, cy, r, true);
        a
    }

    /// A single CW circle contour — a hole. Add it to a solid region (e.g. push
    /// it onto a [`disk`](ArcRegion::disk) via [`push_disk`](ArcRegion::push_disk)
    /// with `solid = false`) to carve an annulus. For a plain ring,
    /// `disk(cx, cy, r_outer).difference(&disk(cx, cy, r_inner))` is simpler.
    pub fn hole(cx: impl Into<Exact>, cy: impl Into<Exact>, r: impl Into<Exact>) -> Self {
        let mut a = ArcRegion::new();
        a.push_disk(cx, cy, r, false);
        a
    }

    /// Add a circle contour: `solid` = CCW filled region, `!solid` = CW hole.
    pub fn push_disk(
        &mut self,
        cx: impl Into<Exact>,
        cy: impl Into<Exact>,
        r: impl Into<Exact>,
        solid: bool,
    ) {
        self.contours.push(Self::circle_contour(&cx.into(), &cy.into(), &r.into(), solid));
    }

    /// Union with another arc region (`self ∪ other`).
    ///
    /// Returns an [`ExactArcRegion`] directly (not a `Result`): arc boolean has
    /// no failure path today. (Contrast [`Region`](crate::region::Region), whose
    /// ops return `Result` because they validate self-intersection.)
    pub fn union(&self, other: &ArcRegion) -> ExactArcRegion {
        arcboolean::boolean(self, other, Op::Union)
    }

    /// Intersection with another arc region (`self ∩ other`). See [`union`](ArcRegion::union).
    pub fn intersection(&self, other: &ArcRegion) -> ExactArcRegion {
        arcboolean::boolean(self, other, Op::Intersection)
    }

    /// Difference (`self − other`). See [`union`](ArcRegion::union).
    pub fn difference(&self, other: &ArcRegion) -> ExactArcRegion {
        arcboolean::boolean(self, other, Op::Difference)
    }

    /// Symmetric difference (`self ⊕ other`). See [`union`](ArcRegion::union).
    pub fn xor(&self, other: &ArcRegion) -> ExactArcRegion {
        arcboolean::boolean(self, other, Op::Xor)
    }

    /// Exact point-in-region test by the non-zero winding rule (ergonomic form
    /// taking coordinates by value).
    pub fn contains(&self, x: impl Into<Exact>, y: impl Into<Exact>) -> bool {
        self.contains_point(&x.into(), &y.into())
    }

    /// Exact point-in-region test by the non-zero winding rule.
    ///
    /// Contract: the rightward ray from `(px, py)` must not pass through a vertex
    /// (`py` off every endpoint y) — satisfied by generic sample points.
    pub fn contains_point(&self, px: &Exact, py: &Exact) -> bool {
        let mut wn = 0i32;
        for c in &self.contours {
            for e in c {
                wn += edge_ray_winding(e, px, py);
            }
        }
        wn != 0
    }
}

/// Winding contribution of one edge to the rightward ray from `(px, py)`.
fn edge_ray_winding(e: &Edge, px: &Exact, py: &Exact) -> i32 {
    match e {
        Edge::Line { p, q } => line_ray_winding(p, q, px, py),
        Edge::Arc(a) => a.ray_winding(px, py),
    }
}

/// Winding contribution of a directed line segment `p → q` (the `wn_PnPoly`
/// half-open rule, upward crossing = `+1`).
fn line_ray_winding(p: &EPoint, q: &EPoint, px: &Exact, py: &Exact) -> i32 {
    let qpt = EPoint::affine(px.clone(), py.clone());
    let p_le = cmp_y(p, &qpt) != Ordering::Greater; // p.y <= py
    let q_le = cmp_y(q, &qpt) != Ordering::Greater; // q.y <= py
    if p_le && !q_le {
        if EPoint::orient2d(p, q, &qpt) == Orientation::Ccw {
            1
        } else {
            0
        }
    } else if !p_le && q_le && EPoint::orient2d(p, q, &qpt) == Orientation::Cw {
        -1
    } else {
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn e(v: i64) -> Exact {
        e_frac(v, 1)
    }
    fn e_frac(n: i64, d: i64) -> Exact {
        let exp = match d {
            1 => 0,
            2 => -1,
            4 => -2,
            _ => panic!("dyadic only"),
        };
        Exact::new(crate::int::BigInt::from_i64(n), exp)
    }
    fn line(p: (i64, i64), q: (i64, i64)) -> Edge {
        Edge::Line { p: EPoint::affine(e(p.0), e(p.1)), q: EPoint::affine(e(q.0), e(q.1)) }
    }

    #[test]
    fn disk_region() {
        let mut r = ArcRegion::new();
        r.push_disk(e(0), e(0), e(1), true);
        // Inside (ray y avoids the y=0 junction line).
        assert!(r.contains_point(&e(0), &e_frac(1, 2))); // (0, 0.5)
        assert!(r.contains_point(&e_frac(1, 2), &e_frac(1, 4))); // (0.5, 0.25)
        // Outside.
        assert!(!r.contains_point(&e(2), &e_frac(1, 2)));
        assert!(!r.contains_point(&e(0), &e(2)));
    }

    #[test]
    fn annulus() {
        // Outer circle r=2 CCW, inner circle r=1 CW → annulus.
        let mut r = ArcRegion::new();
        r.push_disk(e(0), e(0), e(2), true);
        r.push_disk(e(0), e(0), e(1), false);
        // Between r=1 and r=2 → inside.
        assert!(r.contains_point(&e_frac(3, 2), &e_frac(1, 4))); // (1.5, 0.25)
        // Inside inner hole → outside.
        assert!(!r.contains_point(&e_frac(1, 4), &e_frac(1, 4))); // (0.25, 0.25)
        // Outside outer → outside.
        assert!(!r.contains_point(&e(3), &e_frac(1, 4)));
    }

    #[test]
    fn stadium_lines_and_arcs() {
        // Rectangle [0,4]×[-1,1] with semicircular caps (radius 1) at each end.
        // CCW boundary: bottom line, right cap, top line, left cap.
        let right_cap = Arc::from_center(
            EPoint::affine(e(4), e(-1)),
            EPoint::affine(e(4), e(1)),
            e(4),
            e(0),
            true,
        );
        let left_cap = Arc::from_center(
            EPoint::affine(e(0), e(1)),
            EPoint::affine(e(0), e(-1)),
            e(0),
            e(0),
            true,
        );
        let contour = vec![
            line((0, -1), (4, -1)),
            Edge::Arc(right_cap),
            line((4, 1), (0, 1)),
            Edge::Arc(left_cap),
        ];
        let r = ArcRegion { contours: vec![contour] };
        // Inside the rectangle body (ray y=0 misses all vertices at y=±1).
        assert!(r.contains_point(&e(2), &e(0)));
        // Inside the right cap (x between 4 and 5).
        assert!(r.contains_point(&e_frac(9, 2), &e(0))); // (4.5, 0)
        // Inside the left cap (x between -1 and 0).
        assert!(r.contains_point(&e_frac(-1, 2), &e(0))); // (-0.5, 0)
        // Outside past the right cap.
        assert!(!r.contains_point(&e_frac(11, 2), &e(0))); // (5.5, 0)
        // Outside above.
        assert!(!r.contains_point(&e(2), &e(2)));
    }
}
