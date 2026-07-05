//! Boolean operations on line-bounded regions (milestones M5–M7).
//!
//! Pipeline:
//! 1. Extract each operand's directed edges (M5 validity: reject self-intersection).
//! 2. Split every edge at all pairwise intersection points → atomic edges that
//!    meet only at shared endpoints. Coincident atomic edges are deduplicated,
//!    which is exactly how collinear overlap is resolved.
//! 3. Classify each unique atomic edge by the **exact winding** of both operands
//!    on each side (an exact rational interior point per side), and select it iff
//!    the operation's region predicate differs across the two sides.
//! 4. Reconnect the selected, inside-on-left edges into oriented contours.
//!
//! Everything is exact; correctness is validated end-to-end by the membership
//! oracle (`member(result, p) == op(member(A, p), member(B, p))`) and by area
//! identities. This is an O(n²)-ish arrangement approach — correctness first;
//! performance is a later milestone.

use crate::exact::Exact;
use crate::geom::{EPoint, Orientation};
use crate::predicates::{cmp_x, cmp_y, compare_xy_e, segment_intersection_e, SegIntersection};
use crate::region::{Contour, Region};
use crate::scalar::Scalar;
use crate::traits::{ContourSource, RegionSource};
use std::cmp::Ordering;
use std::collections::BTreeMap;

/// The boolean operation to perform.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Union,
    Intersection,
    Difference,
    Xor,
}

impl Op {
    /// The region predicate: is a point with the given A/B membership inside the
    /// result?
    fn f(self, in_a: bool, in_b: bool) -> bool {
        match self {
            Op::Union => in_a || in_b,
            Op::Intersection => in_a && in_b,
            Op::Difference => in_a && !in_b,
            Op::Xor => in_a ^ in_b,
        }
    }
}

/// Errors from a boolean operation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// An operand is not a valid region: two of its edges meet somewhere other
    /// than a shared vertex (a proper crossing, T-junction, or overlap).
    InvalidRegion { operand: char },
}

/// A directed edge (`p → q`) in exact coordinates.
#[derive(Clone)]
struct DEdge {
    p: EPoint,
    q: EPoint,
}

/// Extract the directed edges of a region, dropping zero-length edges.
fn extract_edges<R: RegionSource>(r: &R) -> Vec<DEdge> {
    let mut edges = Vec::new();
    for ci in 0..r.num_contours() {
        let c = r.contour(ci);
        let n = c.num_vertices();
        if n < 2 {
            continue;
        }
        for i in 0..n {
            let s = c.segment(i);
            let p = EPoint::affine(s.start.x.to_exact(), s.start.y.to_exact());
            let q = EPoint::affine(s.end.x.to_exact(), s.end.y.to_exact());
            if !EPoint::same_point(&p, &q) {
                edges.push(DEdge { p, q });
            }
        }
    }
    edges
}

/// Validate that an operand's edges meet only at shared vertices. Returns `false`
/// on any proper crossing, T-junction, or collinear overlap.
fn is_valid(edges: &[DEdge]) -> bool {
    for i in 0..edges.len() {
        for j in (i + 1)..edges.len() {
            match segment_intersection_e(&edges[i].p, &edges[i].q, &edges[j].p, &edges[j].q) {
                SegIntersection::None => {}
                SegIntersection::Overlap(..) => return false,
                SegIntersection::Point(pt) => {
                    let on_i = EPoint::same_point(&pt, &edges[i].p)
                        || EPoint::same_point(&pt, &edges[i].q);
                    let on_j = EPoint::same_point(&pt, &edges[j].p)
                        || EPoint::same_point(&pt, &edges[j].q);
                    if !(on_i && on_j) {
                        return false;
                    }
                }
            }
        }
    }
    true
}

/// Winding number of a set of directed edges at exact point `x` (non-zero winding
/// rule; matches [`Region::contains_point`]).
fn winding_at(edges: &[DEdge], x: &EPoint) -> i32 {
    let mut wn = 0i32;
    for e in edges {
        let a_le = cmp_y(&e.p, x) != Ordering::Greater; // p.y <= x.y
        let b_le = cmp_y(&e.q, x) != Ordering::Greater; // q.y <= x.y
        if a_le && !b_le {
            if EPoint::orient2d(&e.p, &e.q, x) == Orientation::Ccw {
                wn += 1;
            }
        } else if !a_le && b_le && EPoint::orient2d(&e.p, &e.q, x) == Orientation::Cw {
            wn -= 1;
        }
    }
    wn
}

fn cross(ax: &Exact, ay: &Exact, bx: &Exact, by: &Exact) -> Exact {
    &(ax * by) - &(ay * bx)
}

/// A rational point strictly inside the arrangement face on the `dir` side of
/// midpoint `m`, found by shooting a ray from `m` along `dir` to the nearest
/// edge and taking the halfway point (or a unit step into an unbounded face).
fn side_point(m: &EPoint, dir: &(Exact, Exact), all_edges: &[DEdge]) -> EPoint {
    let (dx, dy) = dir;
    let (mx, my, mw) = (&m.x, &m.y, &m.w);
    // Best (nearest) hit: t = tn/td with td > 0, tn > 0.
    let mut best: Option<(Exact, Exact)> = None;
    for e in all_edges {
        let (ax, ay, aw) = (&e.p.x, &e.p.y, &e.p.w);
        let (bx, by, bw) = (&e.q.x, &e.q.y, &e.q.w);
        // E' = A→B direction scaled by aw·bw (> 0): (bx·aw − ax·bw, by·aw − ay·bw)
        let ex = &(bx * aw) - &(ax * bw);
        let ey = &(by * aw) - &(ay * bw);
        let cross_de = cross(dx, dy, &ex, &ey); // cross(D, E')
        if cross_de.is_zero() {
            continue; // ray parallel to edge
        }
        // G' = A − m scaled by aw·mw: (ax·mw − mx·aw, ay·mw − my·aw)
        let gx = &(ax * mw) - &(mx * aw);
        let gy = &(ay * mw) - &(my * aw);
        let mut tn = cross(&gx, &gy, &ex, &ey); // cross(G', E')
        let mut td = &(aw * mw) * &cross_de; // aw·mw·cross(D,E')
        if td.sign() == Ordering::Less {
            tn = -tn;
            td = -td;
        }
        if tn.sign() != Ordering::Greater {
            continue; // t <= 0
        }
        // u = UN/UD, UN = −cross(D,G')·bw, UD = mw·cross(D,E')
        let mut un = -(&cross(dx, dy, &gx, &gy) * bw);
        let mut ud = mw * &cross_de;
        if ud.sign() == Ordering::Less {
            un = -un;
            ud = -ud;
        }
        if un.sign() == Ordering::Less || un.cmp(&ud) == Ordering::Greater {
            continue; // u ∉ [0, 1]
        }
        // Keep the minimum positive t.
        match &best {
            None => best = Some((tn, td)),
            Some((btn, btd)) => {
                // tn/td < btn/btd  ⟺  tn·btd < btn·td   (all positive)
                if (&tn * btd).cmp(&(btn * &td)) == Ordering::Less {
                    best = Some((tn, td));
                }
            }
        }
    }
    match best {
        Some((tn, td)) => {
            // interior at t/2: (2·td·mx + mw·tn·dx, 2·td·my + mw·tn·dy, 2·td·mw)
            let two_td = &Exact::from_i64(2) * &td;
            let x = &(&two_td * mx) + &(&(mw * &tn) * dx);
            let y = &(&two_td * my) + &(&(mw * &tn) * dy);
            let w = &two_td * mw;
            EPoint::homogeneous(x, y, w)
        }
        None => {
            // Unbounded face: step one unit of dir. (mx + mw·dx, my + mw·dy, mw)
            let x = mx + &(mw * dx);
            let y = my + &(mw * dy);
            EPoint::homogeneous(x, y, mw.clone())
        }
    }
}

/// Split an edge at the given interior points and emit atomic sub-edges,
/// preserving the original direction.
fn split_edge(e: &DEdge, mut cuts: Vec<EPoint>) -> Vec<DEdge> {
    if cuts.is_empty() {
        return vec![e.clone()];
    }
    // Sort cut points along the edge direction (by lexicographic order matching
    // the edge's own p→q order).
    let ascending = compare_xy_e(&e.p, &e.q) == Ordering::Less;
    cuts.sort_by(|a, b| {
        let c = compare_xy_e(a, b);
        if ascending {
            c
        } else {
            c.reverse()
        }
    });
    let mut pts = Vec::with_capacity(cuts.len() + 2);
    pts.push(e.p.clone());
    for c in cuts {
        if !EPoint::same_point(pts.last().unwrap(), &c) {
            pts.push(c);
        }
    }
    if !EPoint::same_point(pts.last().unwrap(), &e.q) {
        pts.push(e.q.clone());
    }
    pts.windows(2)
        .map(|w| DEdge { p: w[0].clone(), q: w[1].clone() })
        .collect()
}

/// Canonical key for an undirected segment (for coincident-edge dedup and for
/// vertex identity), built from the two endpoints in lexicographic order.
fn seg_key(p: &EPoint, q: &EPoint) -> (PointKey, PointKey) {
    let (a, b) = if compare_xy_e(p, q) == Ordering::Greater {
        (q, p)
    } else {
        (p, q)
    };
    (PointKey(a.clone()), PointKey(b.clone()))
}

/// A point wrapped for use as an exact map key.
#[derive(Clone)]
struct PointKey(EPoint);
impl PartialEq for PointKey {
    fn eq(&self, o: &Self) -> bool {
        EPoint::same_point(&self.0, &o.0)
    }
}
impl Eq for PointKey {}
impl PartialOrd for PointKey {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for PointKey {
    fn cmp(&self, o: &Self) -> Ordering {
        match cmp_x(&self.0, &o.0) {
            Ordering::Equal => cmp_y(&self.0, &o.0),
            other => other,
        }
    }
}

/// Compute the full boolean of two regions.
pub fn boolean<A, B, T>(a: &A, b: &B, op: Op) -> Result<Region<T>, Error>
where
    T: Scalar,
    A: RegionSource<Scalar = T>,
    B: RegionSource<Scalar = T>,
{
    let a_edges = extract_edges(a);
    let b_edges = extract_edges(b);
    if !is_valid(&a_edges) {
        return Err(Error::InvalidRegion { operand: 'A' });
    }
    if !is_valid(&b_edges) {
        return Err(Error::InvalidRegion { operand: 'B' });
    }

    // All edges together (for arrangement splitting and ray obstacles).
    let mut all: Vec<DEdge> = a_edges.clone();
    all.extend(b_edges.clone());
    let n = all.len();

    // Collect interior cut points per edge from all pairwise intersections.
    let mut cuts: Vec<Vec<EPoint>> = vec![Vec::new(); n];
    let add_cut = |cuts: &mut Vec<Vec<EPoint>>, idx: usize, e: &DEdge, pt: &EPoint| {
        if !EPoint::same_point(pt, &e.p) && !EPoint::same_point(pt, &e.q) {
            cuts[idx].push(pt.clone());
        }
    };
    for i in 0..n {
        for j in (i + 1)..n {
            match segment_intersection_e(&all[i].p, &all[i].q, &all[j].p, &all[j].q) {
                SegIntersection::None => {}
                SegIntersection::Point(pt) => {
                    add_cut(&mut cuts, i, &all[i].clone(), &pt);
                    add_cut(&mut cuts, j, &all[j].clone(), &pt);
                }
                SegIntersection::Overlap(lo, hi) => {
                    for pt in [&lo, &hi] {
                        add_cut(&mut cuts, i, &all[i].clone(), pt);
                        add_cut(&mut cuts, j, &all[j].clone(), pt);
                    }
                }
            }
        }
    }

    // Build atomic edges and deduplicate coincident ones.
    let mut unique: BTreeMap<(PointKey, PointKey), (EPoint, EPoint)> = BTreeMap::new();
    for (i, e) in all.iter().enumerate() {
        for atom in split_edge(e, cuts[i].clone()) {
            let key = seg_key(&atom.p, &atom.q);
            unique.entry(key).or_insert((atom.p.clone(), atom.q.clone()));
        }
    }

    // Classify each unique atomic edge; keep the selected ones oriented so the
    // result interior is on the left.
    let mut selected: Vec<(EPoint, EPoint)> = Vec::new();
    for (p, q) in unique.values() {
        let m = EPoint::midpoint(p, q);
        let (dx, dy) = EPoint::direction(p, q);
        // Left normal of p→q.
        let n_left = (-dy.clone(), dx.clone());
        let n_right = (dy, -dx);
        let lp = side_point(&m, &n_left, &all);
        let rp = side_point(&m, &n_right, &all);
        let in_l = op.f(
            winding_at(&a_edges, &lp) != 0,
            winding_at(&b_edges, &lp) != 0,
        );
        let in_r = op.f(
            winding_at(&a_edges, &rp) != 0,
            winding_at(&b_edges, &rp) != 0,
        );
        if in_l != in_r {
            // Orient so the inside (result) is on the left.
            if in_l {
                selected.push((p.clone(), q.clone()));
            } else {
                selected.push((q.clone(), p.clone()));
            }
        }
    }

    Ok(reconnect::<T>(selected))
}

/// Reconnect directed edges (interior on the left) into oriented contours.
fn reconnect<T: Scalar>(edges: Vec<(EPoint, EPoint)>) -> Region<T> {
    // Assign vertex ids.
    let mut ids: BTreeMap<PointKey, usize> = BTreeMap::new();
    let mut verts: Vec<EPoint> = Vec::new();
    let vid = |p: &EPoint, ids: &mut BTreeMap<PointKey, usize>, verts: &mut Vec<EPoint>| {
        let k = PointKey(p.clone());
        if let Some(&id) = ids.get(&k) {
            id
        } else {
            let id = verts.len();
            verts.push(p.clone());
            ids.insert(k, id);
            id
        }
    };
    // Directed edges as (start, end) vertex ids; adjacency by start vertex.
    let mut de: Vec<(usize, usize)> = Vec::new();
    for (p, q) in &edges {
        let s = vid(p, &mut ids, &mut verts);
        let e = vid(q, &mut ids, &mut verts);
        de.push((s, e));
    }
    let mut out_edges: Vec<Vec<usize>> = vec![Vec::new(); verts.len()];
    for (idx, (s, _)) in de.iter().enumerate() {
        out_edges[*s].push(idx);
    }

    let mut used = vec![false; de.len()];
    let mut region = Region::new();

    for start in 0..de.len() {
        if used[start] {
            continue;
        }
        // Trace a contour beginning at edge `start`.
        let mut contour_pts: Vec<EPoint> = Vec::new();
        let mut cur = start;
        let first_vertex = de[start].0;
        loop {
            used[cur] = true;
            let (s, e) = de[cur];
            contour_pts.push(verts[s].clone());
            if e == first_vertex {
                break;
            }
            // Choose the next unused outgoing edge at vertex `e`, arriving from `s`.
            let next = pick_next(e, s, &de, &out_edges, &used, &verts);
            match next {
                Some(nx) => cur = nx,
                None => break, // dangling (shouldn't happen for valid results)
            }
        }
        if contour_pts.len() >= 3 {
            let vertices: Vec<[T; 2]> = contour_pts
                .iter()
                .map(|p| {
                    let (fx, fy) = p.to_f64();
                    [T::from_f64(fx), T::from_f64(fy)]
                })
                .collect();
            region.contours.push(Contour::polygon(vertices));
        }
    }
    region
}

/// At vertex `v` arriving from `u`, pick the next unused outgoing edge that
/// continues the interior-on-left boundary: the one turning most sharply
/// clockwise (rightward) from the incoming direction.
fn pick_next(
    v: usize,
    u: usize,
    de: &[(usize, usize)],
    out_edges: &[Vec<usize>],
    used: &[bool],
    verts: &[EPoint],
) -> Option<usize> {
    let candidates: Vec<usize> = out_edges[v].iter().copied().filter(|&e| !used[e]).collect();
    if candidates.is_empty() {
        return None;
    }
    if candidates.len() == 1 {
        return Some(candidates[0]);
    }
    // Incoming direction u→v; choose the outgoing edge v→w that makes the
    // smallest clockwise turn (most rightward), i.e. the next edge clockwise.
    let din = EPoint::direction(&verts[u], &verts[v]);
    let mut best: Option<usize> = None;
    for &e in &candidates {
        let w = de[e].1;
        let dout = EPoint::direction(&verts[v], &verts[w]);
        best = Some(match best {
            None => e,
            Some(b) => {
                let bw = de[b].1;
                let dbest = EPoint::direction(&verts[v], &verts[bw]);
                if turn_less_cw(&din, &dout, &dbest) {
                    e
                } else {
                    b
                }
            }
        });
    }
    best
}

/// Is `dout` a smaller clockwise turn from `din` than `dbest`? Compares the two
/// outgoing directions by clockwise angle measured from the incoming direction,
/// using exact cross/dot signs (no `atan2`).
fn turn_less_cw(din: &(Exact, Exact), a: &(Exact, Exact), b: &(Exact, Exact)) -> bool {
    // Order directions by clockwise angle from `din`. We compare `a` and `b`:
    // return true if `a` comes before `b` going clockwise from `din`.
    cw_rank(din, a) < cw_rank(din, b)
}

/// A total clockwise ordering key of direction `d` relative to reference `r`,
/// returned as (half, cross-with-ref) so directions can be compared without
/// trigonometry. Clockwise from `r`: first directions to the right of `r`, then
/// behind, then to the left.
fn cw_rank(r: &(Exact, Exact), d: &(Exact, Exact)) -> (u8, CrossKey) {
    // cross(r, d) < 0  ⇒ d is clockwise (to the right) of r.
    let c = cross(&r.0, &r.1, &d.0, &d.1);
    let dot = &(&r.0 * &d.0) + &(&r.1 * &d.1);
    // Half-plane buckets going clockwise from r:
    //   0: right side (cross < 0)
    //   1: straight behind (cross == 0, dot < 0)
    //   2: left side (cross > 0)
    //   3: same as r (cross == 0, dot > 0)  — a degenerate same-direction edge
    let half = match c.sign() {
        Ordering::Less => 0u8,
        Ordering::Greater => 2u8,
        Ordering::Equal => {
            if dot.sign() == Ordering::Less {
                1
            } else {
                3
            }
        }
    };
    (half, CrossKey(c))
}

/// Wrapper letting us order by cross magnitude within a half-plane.
struct CrossKey(Exact);
impl PartialEq for CrossKey {
    fn eq(&self, o: &Self) -> bool {
        self.0 == o.0
    }
}
impl Eq for CrossKey {}
impl PartialOrd for CrossKey {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for CrossKey {
    fn cmp(&self, o: &Self) -> Ordering {
        // Within the clockwise sweep, a more-negative cross is "more clockwise"
        // first; this orders consistently within a half bucket.
        self.0.cmp(&o.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Point;

    fn sq(x0: f64, y0: f64, s: f64) -> Region<f64> {
        Region::polygon(vec![[x0, y0], [x0 + s, y0], [x0 + s, y0 + s], [x0, y0 + s]])
    }

    #[test]
    fn side_point_inside_square() {
        // all_edges = unit square; classify the bottom edge midpoint's two sides.
        let a = sq(0.0, 0.0, 1.0);
        let edges = extract_edges(&a);
        let m = EPoint::midpoint(
            &EPoint::from_point(&Point::new(0.0, 0.0)),
            &EPoint::from_point(&Point::new(1.0, 0.0)),
        );
        // +y side should land inside (0.5, 0.5); -y side outside.
        let up = side_point(&m, &(Exact::zero(), Exact::one()), &edges);
        let down = side_point(&m, &(Exact::zero(), -Exact::one()), &edges);
        assert!(winding_at(&edges, &up) != 0, "up point inside");
        assert!(winding_at(&edges, &down) == 0, "down point outside");
    }

    #[test]
    fn validity_rejects_self_crossing() {
        // Bowtie: crossing edges → invalid.
        let bad = Region::polygon(vec![[0.0, 0.0], [2.0, 2.0], [2.0, 0.0], [0.0, 2.0]]);
        assert_eq!(
            boolean(&bad, &sq(10.0, 10.0, 1.0), Op::Union),
            Err(Error::InvalidRegion { operand: 'A' })
        );
    }

    fn run(a: &Region<f64>, b: &Region<f64>, op: Op) -> Region<f64> {
        boolean(a, b, op).expect("valid operands")
    }

    #[test]
    fn overlapping_rectangles_areas_and_contours() {
        // A = [0,4]², B = [2,6]². Overlap = [2,4]² (area 4).
        let a = sq(0.0, 0.0, 4.0);
        let b = sq(2.0, 2.0, 4.0);

        let u = run(&a, &b, Op::Union);
        assert_eq!(u.area(), 28.0);
        assert_eq!(u.contours.len(), 1);

        let i = run(&a, &b, Op::Intersection);
        assert_eq!(i.area(), 4.0);
        assert_eq!(i.contours.len(), 1);

        let d = run(&a, &b, Op::Difference);
        assert_eq!(d.area(), 12.0);
        assert_eq!(d.contours.len(), 1);

        let x = run(&a, &b, Op::Xor);
        assert_eq!(x.area(), 24.0);
        // XOR encloses the overlap square as a hole → outer + hole.
        assert_eq!(x.contours.len(), 2);
    }

    #[test]
    fn disjoint_rectangles() {
        let a = sq(0.0, 0.0, 1.0);
        let b = sq(3.0, 3.0, 1.0);
        assert_eq!(run(&a, &b, Op::Union).area(), 2.0);
        assert!(run(&a, &b, Op::Intersection).contours.is_empty());
        assert_eq!(run(&a, &b, Op::Difference).area(), 1.0);
        assert_eq!(run(&a, &b, Op::Xor).area(), 2.0);
    }

    #[test]
    fn nested_and_identical() {
        let big = sq(0.0, 0.0, 10.0);
        let small = sq(3.0, 3.0, 2.0);
        // small ⊂ big.
        assert_eq!(run(&big, &small, Op::Union).area(), 100.0);
        assert_eq!(run(&big, &small, Op::Intersection).area(), 4.0);
        // big − small has a hole.
        let d = run(&big, &small, Op::Difference);
        assert_eq!(d.area(), 96.0);
        assert_eq!(d.contours.len(), 2);
        // Identical.
        assert_eq!(run(&big, &big, Op::Intersection).area(), 100.0);
        assert!(run(&big, &big, Op::Difference).contours.is_empty());
        assert!(run(&big, &big, Op::Xor).contours.is_empty());
    }

    /// Membership oracle: for points off all boundaries,
    /// `member(result, p) == op(member(A, p), member(B, p))`.
    fn oracle(a: &Region<f64>, b: &Region<f64>, op: Op) {
        let r = run(a, b, op);
        // Half-integer grid over [-1, 8]² avoids all integer-coordinate boundaries.
        for gx in -2..16 {
            for gy in -2..16 {
                let px = gx as f64 * 0.5 + 0.25;
                let py = gy as f64 * 0.5 + 0.25;
                let want = op.f(a.contains_point(&px, &py), b.contains_point(&px, &py));
                let got = r.contains_point(&px, &py);
                assert_eq!(got, want, "op {op:?} at ({px},{py})");
            }
        }
    }

    #[test]
    fn membership_oracle_rectangles() {
        let a = sq(0.0, 0.0, 4.0);
        let b = sq(2.0, 2.0, 4.0);
        for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
            oracle(&a, &b, op);
        }
        // L-shape ∪ overlapping square, various placements.
        let c = sq(1.0, 1.0, 5.0);
        for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
            oracle(&a, &c, op);
        }
    }

    fn rect(x0: f64, y0: f64, w: f64, h: f64) -> Region<f64> {
        Region::polygon(vec![[x0, y0], [x0 + w, y0], [x0 + w, y0 + h], [x0, y0 + h]])
    }

    #[test]
    fn shared_edge_collinear_union() {
        // Two rectangles sharing the edge x = 2 → union is one 4×2 rectangle.
        let a = rect(0.0, 0.0, 2.0, 2.0);
        let b = rect(2.0, 0.0, 2.0, 2.0);
        let u = run(&a, &b, Op::Union);
        assert_eq!(u.area(), 8.0);
        assert_eq!(u.contours.len(), 1);
        // Intersection of edge-sharing rectangles is empty (measure zero).
        assert!(run(&a, &b, Op::Intersection).contours.is_empty());
    }

    #[test]
    fn concave_plus_shape_oracle() {
        // A plus/cross shape (concave) combined with a rectangle.
        let plus = Region::polygon(vec![
            [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [3.0, 1.0], [3.0, 2.0], [2.0, 2.0],
            [2.0, 3.0], [1.0, 3.0], [1.0, 2.0], [0.0, 2.0], [0.0, 1.0], [1.0, 1.0],
        ]);
        let r = rect(0.0, 0.0, 2.0, 2.0);
        for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
            oracle(&plus, &r, op);
        }
    }

    #[test]
    fn random_rectangles_oracle_and_area_identity() {
        let mut rng = crate::rng::SplitMix64::new(0xB001);
        for _ in 0..400 {
            let a = rect(
                rng.range_i64(-2, 4) as f64,
                rng.range_i64(-2, 4) as f64,
                rng.range_i64(1, 5) as f64,
                rng.range_i64(1, 5) as f64,
            );
            let b = rect(
                rng.range_i64(-2, 4) as f64,
                rng.range_i64(-2, 4) as f64,
                rng.range_i64(1, 5) as f64,
                rng.range_i64(1, 5) as f64,
            );
            for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
                let r = run(&a, &b, op);
                for gx in -6..20 {
                    for gy in -6..20 {
                        let px = gx as f64 * 0.5 + 0.25;
                        let py = gy as f64 * 0.5 + 0.25;
                        let want = op.f(a.contains_point(&px, &py), b.contains_point(&px, &py));
                        assert_eq!(r.contains_point(&px, &py), want, "op {op:?} ({px},{py})");
                    }
                }
            }
            // Area identity: |A∪B| = |A| + |B| − |A∩B| (exact, doubled).
            let au = run(&a, &b, Op::Union).signed_area_2x();
            let ai = run(&a, &b, Op::Intersection).signed_area_2x();
            assert_eq!(&au + &ai, &a.signed_area_2x() + &b.signed_area_2x(), "area identity");
        }
    }
}
