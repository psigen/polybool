//! The plain-old-data region types and the exact point-in-region test
//! (milestone M3).
//!
//! [`Region`] is both the batteries-included input and the default output. It is
//! a flat list of oriented [`Contour`]s with the convention **CCW = solid,
//! CW = hole**; "inside" is defined by the **non-zero winding rule**.

use crate::exact::Exact;
use crate::geom::{Orientation, Point};
use crate::predicates::orient2d;
use crate::scalar::Scalar;
use crate::traits::{ContourSource, PointRef, RegionSource, SegmentKind, SegmentView};

/// One closed boundary loop.
///
/// `vertices[i]` is the `i`-th vertex. `edges[i]` is the **curve kind** of the
/// edge leaving vertex `i` (edge `i → i+1 mod n`): [`SegmentKind::Line`], a DXF
/// [`Arc`](SegmentKind::Arc), or a center-based [`ArcCenter`](SegmentKind::ArcCenter).
/// `edges` may be **empty**, meaning every edge is straight; otherwise
/// `edges.len() == vertices.len()`. Arc kinds are honored from milestone M8.
#[derive(Clone, Debug, PartialEq)]
pub struct Contour<T> {
    pub vertices: Vec<[T; 2]>,
    pub edges: Vec<SegmentKind<T>>,
    pub closed: bool,
}

impl<T: Scalar> Contour<T> {
    /// A straight-edged closed polygon from vertices.
    pub fn polygon(vertices: Vec<[T; 2]>) -> Self {
        Contour { vertices, edges: Vec::new(), closed: true }
    }

    /// A closed contour with an explicit curve kind per edge (`edges.len() == n`).
    pub fn with_edges(vertices: Vec<[T; 2]>, edges: Vec<SegmentKind<T>>) -> Self {
        assert_eq!(vertices.len(), edges.len(), "one edge kind per edge");
        Contour { vertices, edges, closed: true }
    }

    /// A closed contour from DXF-style bulges (`bulge = tan(¼·included-angle)`,
    /// `0 = straight`), converted to explicit edge kinds **at construction** —
    /// so iteration never re-derives the kind (`bulges.len() == n`).
    pub fn with_bulges(vertices: Vec<[T; 2]>, bulges: Vec<T>) -> Self {
        assert_eq!(vertices.len(), bulges.len(), "one bulge per edge");
        let edges = bulges
            .into_iter()
            .map(|b| if is_zero(&b) { SegmentKind::Line } else { SegmentKind::Arc { bulge: b } })
            .collect();
        Contour { vertices, edges, closed: true }
    }

    /// Exact signed area × 2 of this contour alone (line-only; positive = CCW).
    fn signed_area_2x(&self) -> Exact {
        let n = self.vertices.len();
        let mut acc = Exact::zero();
        for i in 0..n {
            let a = &self.vertices[i];
            let b = &self.vertices[(i + 1) % n];
            // x_a·y_b − x_b·y_a
            let term = &(&a[0].to_exact() * &b[1].to_exact()) - &(&b[0].to_exact() * &a[1].to_exact());
            acc = &acc + &term;
        }
        acc
    }

    /// Orientation of the contour from its signed area (line-only).
    pub fn orientation(&self) -> Orientation {
        Orientation::from_sign(self.signed_area_2x().sign())
    }
}

/// A region: a flat set of oriented contours.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Region<T> {
    pub contours: Vec<Contour<T>>,
}

impl<T: Scalar> Region<T> {
    /// An empty region.
    pub fn new() -> Self {
        Region { contours: Vec::new() }
    }

    /// A region from a single polygon (straight edges).
    pub fn polygon(vertices: Vec<[T; 2]>) -> Self {
        Region { contours: vec![Contour::polygon(vertices)] }
    }

    /// Axis-aligned rectangle with lower-left corner `(x, y)` and size `w × h`
    /// (CCW-oriented, i.e. solid). The `T: Add` bound is required only here, so
    /// the region type itself stays fully generic; `f64` and `i64` both satisfy
    /// it.
    pub fn rectangle(x: T, y: T, w: T, h: T) -> Self
    where
        T: core::ops::Add<Output = T>,
    {
        let x1 = x.clone() + w;
        let y1 = y.clone() + h;
        Region::polygon(vec![[x.clone(), y.clone()], [x1.clone(), y.clone()], [x1, y1.clone()], [x, y1]])
    }

    /// Axis-aligned square with lower-left corner `(x, y)` and side `s` (CCW).
    pub fn square(x: T, y: T, s: T) -> Self
    where
        T: core::ops::Add<Output = T>,
    {
        Region::rectangle(x, y, s.clone(), s)
    }

    /// Add a contour.
    pub fn push(&mut self, c: Contour<T>) {
        self.contours.push(c);
    }

    /// Exact signed area × 2 over all contours (line-only). Sign = net winding
    /// orientation; magnitude/2 is the enclosed area. Exact even for integer
    /// polygons with half-integer area (the ×2 keeps it integral).
    pub fn signed_area_2x(&self) -> Exact {
        let mut acc = Exact::zero();
        for c in &self.contours {
            acc = &acc + &c.signed_area_2x();
        }
        acc
    }

    /// Enclosed area as `f64` — the unsigned magnitude (lossy convenience;
    /// `signed_area_2x` is the exact primitive).
    pub fn area(&self) -> f64 {
        self.signed_area().abs()
    }

    /// Signed enclosed area as `f64` (negative for a net-CW region; lossy —
    /// `signed_area_2x` is the exact primitive).
    pub fn signed_area(&self) -> f64 {
        self.signed_area_2x().to_f64() * 0.5
    }

    /// Union with another region (`self ∪ other`).
    pub fn union<R: RegionSource<Scalar = T>>(
        &self,
        other: &R,
    ) -> Result<Region<T>, crate::boolean::Error> {
        crate::boolean::boolean(self, other, crate::boolean::Op::Union)
    }

    /// Intersection with another region (`self ∩ other`).
    pub fn intersection<R: RegionSource<Scalar = T>>(
        &self,
        other: &R,
    ) -> Result<Region<T>, crate::boolean::Error> {
        crate::boolean::boolean(self, other, crate::boolean::Op::Intersection)
    }

    /// Difference (`self − other`).
    pub fn difference<R: RegionSource<Scalar = T>>(
        &self,
        other: &R,
    ) -> Result<Region<T>, crate::boolean::Error> {
        crate::boolean::boolean(self, other, crate::boolean::Op::Difference)
    }

    /// Symmetric difference (`self ⊕ other`).
    pub fn xor<R: RegionSource<Scalar = T>>(
        &self,
        other: &R,
    ) -> Result<Region<T>, crate::boolean::Error> {
        crate::boolean::boolean(self, other, crate::boolean::Op::Xor)
    }

    /// Exact point-in-region test by the non-zero winding rule (ergonomic form
    /// taking coordinates by value).
    pub fn contains(&self, x: T, y: T) -> bool {
        self.contains_point(&x, &y)
    }

    /// Exact point-in-region test by the non-zero winding rule (line-only).
    ///
    /// Uses the half-open crossing convention, so it is consistent for query
    /// points not lying exactly on a boundary edge (the case the membership
    /// oracle relies on). Points exactly on the boundary get a
    /// convention-dependent answer.
    ///
    /// Internal by-reference form behind the public [`contains`](Region::contains).
    pub(crate) fn contains_point(&self, x: &T, y: &T) -> bool {
        let p = Point::new(x.clone(), y.clone());
        let mut wn: i32 = 0;
        for c in &self.contours {
            let n = c.vertices.len();
            if n < 3 {
                continue;
            }
            for i in 0..n {
                let a = Point::new(c.vertices[i][0].clone(), c.vertices[i][1].clone());
                let b = Point::new(
                    c.vertices[(i + 1) % n][0].clone(),
                    c.vertices[(i + 1) % n][1].clone(),
                );
                let a_below = a.y <= p.y;
                let b_below = b.y <= p.y;
                if a_below && !b_below {
                    // Upward crossing: count if p is strictly left of a→b.
                    if orient2d(&a, &b, &p) == Orientation::Ccw {
                        wn += 1;
                    }
                } else if !a_below && b_below {
                    // Downward crossing: count if p is strictly right of a→b.
                    if orient2d(&a, &b, &p) == Orientation::Cw {
                        wn -= 1;
                    }
                }
            }
        }
        wn != 0
    }
}

/// Is a scalar exactly zero? (bulge test)
fn is_zero<T: Scalar>(v: &T) -> bool {
    v.partial_cmp(&T::from_f64(0.0)) == Some(core::cmp::Ordering::Equal)
}

// ----- input-trait impls: Region/Contour are themselves valid input sources ---

impl<T: Scalar> ContourSource for Contour<T> {
    type Scalar = T;
    fn num_vertices(&self) -> usize {
        self.vertices.len()
    }
    fn is_closed(&self) -> bool {
        self.closed
    }
    fn vertex(&self, i: usize) -> PointRef<'_, T> {
        PointRef::borrowed(&self.vertices[i][0], &self.vertices[i][1])
    }
    fn segment(&self, i: usize) -> SegmentView<'_, T> {
        let n = self.vertices.len();
        let j = (i + 1) % n;
        // Empty `edges` ⇒ all-straight; otherwise the stored kind (no is_zero).
        let kind = self.edges.get(i).cloned().unwrap_or(SegmentKind::Line);
        SegmentView {
            start: PointRef::borrowed(&self.vertices[i][0], &self.vertices[i][1]),
            end: PointRef::borrowed(&self.vertices[j][0], &self.vertices[j][1]),
            kind,
        }
    }
}

impl<T: Scalar> ContourSource for &Contour<T> {
    type Scalar = T;
    fn num_vertices(&self) -> usize {
        (**self).num_vertices()
    }
    fn is_closed(&self) -> bool {
        (**self).is_closed()
    }
    fn vertex(&self, i: usize) -> PointRef<'_, T> {
        (**self).vertex(i)
    }
    fn segment(&self, i: usize) -> SegmentView<'_, T> {
        (**self).segment(i)
    }
}

impl<T: Scalar> RegionSource for Region<T> {
    type Scalar = T;
    type Contour<'a>
        = &'a Contour<T>
    where
        Self: 'a;
    fn num_contours(&self) -> usize {
        self.contours.len()
    }
    fn contour(&self, i: usize) -> Self::Contour<'_> {
        &self.contours[i]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sq(x0: f64, y0: f64, s: f64) -> Vec<[f64; 2]> {
        // CCW unit-ish square.
        vec![[x0, y0], [x0 + s, y0], [x0 + s, y0 + s], [x0, y0 + s]]
    }

    #[test]
    fn area_and_orientation() {
        let ccw = Contour::polygon(sq(0.0, 0.0, 2.0));
        assert_eq!(ccw.orientation(), Orientation::Ccw);
        assert_eq!(Region { contours: vec![ccw] }.area(), 4.0);

        // Reversed → CW, negative signed area.
        let mut v = sq(0.0, 0.0, 2.0);
        v.reverse();
        let cw = Contour::polygon(v);
        assert_eq!(cw.orientation(), Orientation::Cw);
    }

    #[test]
    fn with_edges_kinds_round_trip() {
        // A mix the old bulge-vec couldn't represent: a line, a DXF bulge-arc, and
        // an exact-friendly center-arc. Each kind must come back from segment().
        let verts = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        let kinds = vec![
            SegmentKind::Line,
            SegmentKind::Arc { bulge: 0.5 },
            SegmentKind::ArcCenter { cx: 2.0, cy: 4.0, ccw: true },
            SegmentKind::Line,
        ];
        let c = Contour::with_edges(verts, kinds.clone());
        for (i, want) in kinds.iter().enumerate() {
            assert_eq!(&c.segment(i).kind, want, "edge {i}");
        }
        // An all-straight polygon keeps `edges` empty and yields Line everywhere.
        let p = Contour::polygon(sq(0.0, 0.0, 3.0));
        assert!(p.edges.is_empty());
        for i in 0..4 {
            assert_eq!(p.segment(i).kind, SegmentKind::Line);
        }
    }

    #[test]
    fn with_bulges_converts_to_explicit_kinds() {
        // bulge 0 → Line, nonzero → Arc { bulge }; verified through segment().
        let c = Contour::with_bulges(sq(0.0, 0.0, 2.0), vec![0.0, 0.25, 0.0, -0.5]);
        assert_eq!(c.edges.len(), 4);
        assert_eq!(c.segment(0).kind, SegmentKind::Line);
        assert_eq!(c.segment(1).kind, SegmentKind::Arc { bulge: 0.25 });
        assert_eq!(c.segment(2).kind, SegmentKind::Line);
        assert_eq!(c.segment(3).kind, SegmentKind::Arc { bulge: -0.5 });
    }

    #[test]
    fn contains_point_square() {
        let r = Region::polygon(sq(0.0, 0.0, 10.0));
        assert!(r.contains_point(&5.0, &5.0));
        assert!(!r.contains_point(&-1.0, &5.0));
        assert!(!r.contains_point(&15.0, &5.0));
        assert!(!r.contains_point(&5.0, &-1.0));
        assert!(!r.contains_point(&5.0, &11.0));
    }

    #[test]
    fn contains_point_with_hole() {
        // Outer CCW 0..10, inner hole CW 3..7.
        let outer = Contour::polygon(sq(0.0, 0.0, 10.0));
        let mut hole_v = sq(3.0, 3.0, 4.0);
        hole_v.reverse(); // CW
        let hole = Contour::polygon(hole_v);
        let r = Region { contours: vec![outer, hole] };
        assert!(r.contains_point(&1.0, &1.0), "in solid ring");
        assert!(!r.contains_point(&5.0, &5.0), "in hole → outside");
        assert!(!r.contains_point(&20.0, &5.0), "far outside");
        // Area = 100 - 16 = 84.
        assert_eq!(r.area(), 84.0);
    }

    #[test]
    fn integer_region_exact_area() {
        let r = Region::polygon(vec![[0i64, 0], [3, 0], [3, 2], [0, 2]]);
        // 2× area = 12, exact.
        assert_eq!(r.signed_area_2x(), Exact::from_i64(12));
        assert!(r.contains_point(&1, &1));
        assert!(!r.contains_point(&4, &1));
    }

    #[test]
    fn region_source_roundtrip_iteration() {
        let r = Region::polygon(sq(0.0, 0.0, 2.0));
        assert_eq!(r.num_contours(), 1);
        let c = r.contour(0);
        assert_eq!(c.num_vertices(), 4);
        // Iterate segments via the trait; each is a Line.
        for i in 0..c.num_vertices() {
            let s = c.segment(i);
            assert!(matches!(s.kind, SegmentKind::Line));
            let p = s.start.to_point();
            assert_eq!(p, Point::new(r.contours[0].vertices[i][0], r.contours[0].vertices[i][1]));
        }
    }
}
