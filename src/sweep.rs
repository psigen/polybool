//! Bentley–Ottmann sweep over line segments (milestone M4).
//!
//! This reports every point where two or more input segments meet. It is the
//! engine the boolean algorithm (M5–M7) is built on; for now it only *reports*
//! intersections, validated against a brute-force O(n²) reference.
//!
//! Algorithm: de Berg's event-point handling, swept left-to-right (increasing x,
//! ties increasing y). At each event point `p` we gather the segments whose left
//! endpoint is `p` (`U`), whose right endpoint is `p` (`L`), and that contain `p`
//! in their interior (`C`), then reorder the status and test the newly adjacent
//! pairs for intersections to the right of `p`.
//!
//! The status is a `Vec` ordered bottom-to-top by y at the sweep line; insertion
//! is linear (O(n) per op → O(n²) overall). This is correctness-first; a
//! balanced structure is the M14 performance optimization. All ordering uses the
//! exact predicates, so the comparator is a consistent strict weak order.
//!
//! **Scope note:** vertical segments are not yet handled (see [`is_vertical`]);
//! the M4 validation runs on non-vertical inputs. Vertical/grid support and the
//! collinear-overlap cases come next.
//!
//! This standalone Bentley–Ottmann engine is validated by its own tests but is
//! **not yet wired into the boolean pipeline** (which uses the O(n²) arrangement
//! in `boolean.rs`); it is kept for the planned performance milestone. Hence the
//! module-wide `dead_code` allowance.
#![allow(dead_code)]

use crate::geom::{EPoint, Orientation, Point};
use crate::predicates::{
    compare_xy_e, contains_interior_e, segment_intersection_e, SegIntersection,
};
use crate::scalar::Scalar;
use std::collections::{BTreeMap, HashSet};

/// A sweep segment with endpoints normalized so `a <= b` by `compare_xy`.
#[derive(Clone, Debug)]
pub struct Segment {
    pub a: EPoint,
    pub b: EPoint,
}

impl Segment {
    /// Build from two exact endpoints, normalizing left/right order.
    pub fn new(p: EPoint, q: EPoint) -> Self {
        if compare_xy_e(&p, &q) == std::cmp::Ordering::Greater {
            Segment { a: q, b: p }
        } else {
            Segment { a: p, b: q }
        }
    }

    /// From an input point pair.
    pub fn from_points<T: Scalar>(p: &Point<T>, q: &Point<T>) -> Self {
        Segment::new(EPoint::from_point(p), EPoint::from_point(q))
    }
}

/// Is this segment vertical (both endpoints share an x)? Handled by the sweep;
/// exposed for diagnostics/tests.
pub fn is_vertical(s: &Segment) -> bool {
    // x_a/w_a == x_b/w_b  ⟺  x_a·w_b == x_b·w_a
    (&s.a.x * &s.b.w).cmp(&(&s.b.x * &s.a.w)) == std::cmp::Ordering::Equal
}

/// Ordering key for the event queue: exact lexicographic point order.
#[derive(Clone)]
struct Key(EPoint);
impl PartialEq for Key {
    fn eq(&self, o: &Self) -> bool {
        compare_xy_e(&self.0, &o.0) == std::cmp::Ordering::Equal
    }
}
impl Eq for Key {}
impl PartialOrd for Key {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Key {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        compare_xy_e(&self.0, &o.0)
    }
}

#[derive(Default)]
struct EventData {
    /// Segment ids whose left endpoint is this event point.
    u: Vec<usize>,
}

/// Report all points where two or more of the given segments meet.
///
/// Returns the distinct meeting points, sorted lexicographically. Panics on a
/// vertical input segment (unsupported for now).
pub fn sweep_intersections<T: Scalar>(input: &[(Point<T>, Point<T>)]) -> Vec<EPoint> {
    let segments: Vec<Segment> = input
        .iter()
        .map(|(p, q)| Segment::from_points(p, q))
        .collect();
    sweep_segments(&segments)
}

/// Core sweep on already-built [`Segment`]s.
///
/// Handles vertical and horizontal segments. Collinear *overlapping* segments
/// are reported only at their endpoints for now (full overlap handling arrives
/// with the boolean labeling); see [`find_event`].
pub fn sweep_segments(segments: &[Segment]) -> Vec<EPoint> {
    // Event queue.
    let mut queue: BTreeMap<Key, EventData> = BTreeMap::new();
    for (i, s) in segments.iter().enumerate() {
        queue.entry(Key(s.a.clone())).or_default().u.push(i);
        queue.entry(Key(s.b.clone())).or_default();
    }

    let mut status: Vec<usize> = Vec::new();
    let mut report: Vec<EPoint> = Vec::new();

    while let Some((key, data)) = queue.pop_first() {
        let p = key.0;
        let u = data.u;

        // Find L (right endpoint == p) and C (interior contains p) from status.
        // Both "pass through" p and will be removed; C is also reinserted.
        let mut l_ids: HashSet<usize> = HashSet::new();
        let mut c_ids: Vec<usize> = Vec::new();
        for &sid in &status {
            let s = &segments[sid];
            if EPoint::same_point(&s.b, &p) {
                l_ids.insert(sid);
            } else if contains_interior_e(&s.a, &s.b, &p) {
                c_ids.push(sid);
            }
        }

        let incident = u.len() + l_ids.len() + c_ids.len();
        if incident >= 2 {
            report.push(p.clone());
        }

        // Neighbors bracketing the removed block (before removal).
        let mut lc_ids: HashSet<usize> = l_ids.clone();
        lc_ids.extend(c_ids.iter().copied());
        let positions: Vec<usize> = status
            .iter()
            .enumerate()
            .filter(|(_, s)| lc_ids.contains(s))
            .map(|(i, _)| i)
            .collect();
        let below_id = positions
            .first()
            .and_then(|&mn| if mn > 0 { Some(status[mn - 1]) } else { None });
        let above_id = positions
            .last()
            .and_then(|&mx| status.get(mx + 1).copied());

        // Remove L ∪ C.
        status.retain(|s| !lc_ids.contains(s));

        // Reinsert U ∪ C, ordered at x just right of p.
        let reinsert: Vec<usize> = u.iter().copied().chain(c_ids.iter().copied()).collect();
        for &sid in &reinsert {
            insert_status(&mut status, sid, segments, &p);
        }

        if reinsert.is_empty() {
            if let (Some(b), Some(a)) = (below_id, above_id) {
                find_event(&mut queue, segments, b, a, &p);
            }
        } else {
            let ins_positions: Vec<usize> = status
                .iter()
                .enumerate()
                .filter(|(_, s)| reinsert.contains(s))
                .map(|(i, _)| i)
                .collect();
            let bottom = *ins_positions.iter().min().unwrap();
            let top = *ins_positions.iter().max().unwrap();
            if bottom > 0 {
                find_event(&mut queue, segments, status[bottom - 1], status[bottom], &p);
            }
            if top + 1 < status.len() {
                find_event(&mut queue, segments, status[top], status[top + 1], &p);
            }
        }
    }

    report
}

/// Order of segment `s` (which passes through `p`) versus status member `t`, at
/// the sweep position just to the right of `p`. `Greater` means `s` is above `t`.
fn seg_order_at(s: &Segment, t: &Segment, p: &EPoint) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    match EPoint::orient2d(&t.a, &t.b, p) {
        Orientation::Ccw => Greater, // p (=s) is above line t
        Orientation::Cw => Less,
        Orientation::Collinear => {
            // t also passes through p → tie-break by outgoing direction (slope).
            match EPoint::orient2d(p, &s.b, &t.b) {
                Orientation::Ccw => Less,  // t.b left of p→s.b ⇒ t above ⇒ s below
                Orientation::Cw => Greater,
                Orientation::Collinear => Equal, // same ray (overlap)
            }
        }
    }
}

/// Insert `sid` (whose left endpoint or interior is at `p`) into the y-ordered
/// status at the correct position.
fn insert_status(status: &mut Vec<usize>, sid: usize, segments: &[Segment], p: &EPoint) {
    let s = &segments[sid];
    let mut idx = status.len();
    for (k, &tid) in status.iter().enumerate() {
        if seg_order_at(s, &segments[tid], p) == std::cmp::Ordering::Less {
            idx = k;
            break;
        }
    }
    status.insert(idx, sid);
}

/// If segments `lo` and `hi` intersect strictly to the right of `p`, schedule
/// the intersection as an event (deduplicated by the queue).
fn find_event(
    queue: &mut BTreeMap<Key, EventData>,
    segments: &[Segment],
    lo: usize,
    hi: usize,
    p: &EPoint,
) {
    let s = &segments[lo];
    let t = &segments[hi];
    if let SegIntersection::Point(x) = segment_intersection_e(&s.a, &s.b, &t.a, &t.b) {
        if compare_xy_e(&x, p) == std::cmp::Ordering::Greater {
            queue.entry(Key(x)).or_default();
        }
    }
    // Collinear overlaps are handled in a later milestone.
}

/// Brute-force O(n²) reference: every point where two segments meet.
pub fn brute_force_intersections(segments: &[Segment]) -> Vec<EPoint> {
    let mut pts: BTreeMap<Key, ()> = BTreeMap::new();
    for i in 0..segments.len() {
        for j in (i + 1)..segments.len() {
            match segment_intersection_e(
                &segments[i].a,
                &segments[i].b,
                &segments[j].a,
                &segments[j].b,
            ) {
                SegIntersection::Point(p) => {
                    pts.insert(Key(p), ());
                }
                SegIntersection::Overlap(lo, hi) => {
                    pts.insert(Key(lo), ());
                    pts.insert(Key(hi), ());
                }
                SegIntersection::None => {}
            }
        }
    }
    pts.into_keys().map(|k| k.0).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::SplitMix64;

    fn seg(x0: f64, y0: f64, x1: f64, y1: f64) -> Segment {
        Segment::new(
            EPoint::from_point(&Point::new(x0, y0)),
            EPoint::from_point(&Point::new(x1, y1)),
        )
    }

    fn point_set(v: &[EPoint]) -> Vec<(String, String)> {
        // Canonical string form for set comparison (exact, via debug of normalized).
        let mut out: Vec<(String, String)> = v
            .iter()
            .map(|p| {
                (
                    format!("{:?}", (&p.x * &p.w).cmp(&crate::exact::Exact::zero())),
                    format!("{:?}/{:?}", p.x, p.w),
                )
            })
            .collect();
        out.sort();
        out
    }

    /// Compare two point lists as exact sets.
    fn same_set(a: &[EPoint], b: &[EPoint]) -> bool {
        if a.len() != b.len() {
            return false;
        }
        // Each point in a must be exactly present in b.
        let mut used = vec![false; b.len()];
        for pa in a {
            let mut found = false;
            for (j, pb) in b.iter().enumerate() {
                if !used[j] && EPoint::same_point(pa, pb) {
                    used[j] = true;
                    found = true;
                    break;
                }
            }
            if !found {
                return false;
            }
        }
        true
    }

    #[test]
    fn single_crossing() {
        let segs = vec![seg(0.0, 0.0, 4.0, 4.0), seg(0.0, 4.0, 4.0, 0.0)];
        let got = sweep_segments(&segs);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].to_f64(), (2.0, 2.0));
    }

    #[test]
    fn no_crossing() {
        let segs = vec![seg(0.0, 0.0, 1.0, 0.0), seg(0.0, 1.0, 1.0, 1.0)];
        assert!(sweep_segments(&segs).is_empty());
    }

    #[test]
    fn three_through_one_point() {
        // Three segments all crossing at the origin.
        let segs = vec![
            seg(-1.0, -1.0, 1.0, 1.0),
            seg(-1.0, 1.0, 1.0, -1.0),
            seg(-1.0, 0.0, 1.0, 0.0),
        ];
        let got = sweep_segments(&segs);
        assert_eq!(got.len(), 1, "one common point");
        assert_eq!(got[0].to_f64(), (0.0, 0.0));
    }

    #[test]
    fn shared_endpoint_reported() {
        // Two segments meeting only at a shared endpoint.
        let segs = vec![seg(0.0, 0.0, 2.0, 2.0), seg(2.0, 2.0, 4.0, 0.0)];
        let got = sweep_segments(&segs);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].to_f64(), (2.0, 2.0));
    }

    #[test]
    fn vertical_horizontal_crossing() {
        // A vertical and a horizontal segment crossing at (2, 2).
        let segs = vec![seg(2.0, 0.0, 2.0, 5.0), seg(0.0, 2.0, 5.0, 2.0)];
        let got = sweep_segments(&segs);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].to_f64(), (2.0, 2.0));
    }

    #[test]
    fn two_rectangles_overlap_edges() {
        // Edges of two overlapping axis-aligned rectangles (as loose segments).
        // R1 = [0,4]×[0,4], R2 = [2,6]×[2,6]. Their edges cross at (4,2),(2,4).
        let r = |x0: f64, y0: f64, x1: f64, y1: f64| {
            vec![
                seg(x0, y0, x1, y0),
                seg(x1, y0, x1, y1),
                seg(x1, y1, x0, y1),
                seg(x0, y1, x0, y0),
            ]
        };
        let mut segs = r(0.0, 0.0, 4.0, 4.0);
        segs.extend(r(2.0, 2.0, 6.0, 6.0));
        let got = sweep_segments(&segs);
        let want = brute_force_intersections(&segs);
        assert!(
            same_set(&got, &want),
            "rect edges: sweep={:?} brute={:?}",
            point_set(&got),
            point_set(&want)
        );
        // The two proper crossings (4,2) and (2,4) plus the 8 rectangle corners.
        assert_eq!(got.len(), 10);
    }

    #[test]
    fn grid_of_lines() {
        // k horizontal and k vertical lines → k² grid crossings, all with verticals.
        let k = 5;
        let mut segs = Vec::new();
        for i in 0..k {
            segs.push(seg(-1.0, i as f64, (k + 1) as f64, i as f64)); // horizontal
            segs.push(seg(i as f64, -1.0, i as f64, (k + 1) as f64)); // vertical
        }
        let got = sweep_segments(&segs);
        let want = brute_force_intersections(&segs);
        assert!(same_set(&got, &want), "grid mismatch");
        assert_eq!(got.len(), k * k, "expected k² crossings");
    }

    /// Detect whether any pair of segments overlaps collinearly (the case the
    /// sweep does not yet fully report — used to skip such trials below).
    fn has_overlap(segs: &[Segment]) -> bool {
        for i in 0..segs.len() {
            for j in (i + 1)..segs.len() {
                if let SegIntersection::Overlap(..) =
                    segment_intersection_e(&segs[i].a, &segs[i].b, &segs[j].a, &segs[j].b)
                {
                    return true;
                }
            }
        }
        false
    }

    #[test]
    fn matches_brute_force_random_with_verticals() {
        // Allow vertical (and horizontal) segments; skip only trials that contain
        // a collinear overlap (a documented gap, handled in a later milestone).
        let mut rng = SplitMix64::new(0xF00D);
        let mut tested = 0;
        for _ in 0..4000 {
            let n = 2 + (rng.next_u64() % 10) as usize;
            let mut segs = Vec::new();
            for _ in 0..n {
                loop {
                    let x0 = rng.range_i64(-5, 5) as f64;
                    let y0 = rng.range_i64(-5, 5) as f64;
                    let x1 = rng.range_i64(-5, 5) as f64;
                    let y1 = rng.range_i64(-5, 5) as f64;
                    if x0 == x1 && y0 == y1 {
                        continue; // degenerate point
                    }
                    segs.push(seg(x0, y0, x1, y1));
                    break;
                }
            }
            if has_overlap(&segs) {
                continue;
            }
            tested += 1;
            let got = sweep_segments(&segs);
            let want = brute_force_intersections(&segs);
            assert!(same_set(&got, &want), "vertical-inclusive mismatch");
        }
        assert!(tested > 2000, "expected many non-overlap trials, got {tested}");
    }

    #[test]
    fn matches_brute_force_random() {
        let mut rng = SplitMix64::new(0x5EED);
        for trial in 0..3000 {
            let n = 2 + (rng.next_u64() % 10) as usize;
            let mut segs = Vec::new();
            for _ in 0..n {
                // Random endpoints on a coarse-ish grid to create some coincidences,
                // but reject verticals (unsupported for now).
                loop {
                    let x0 = rng.range_i64(-6, 6) as f64;
                    let y0 = rng.range_i64(-6, 6) as f64;
                    let x1 = rng.range_i64(-6, 6) as f64;
                    let y1 = rng.range_i64(-6, 6) as f64;
                    if x0 == x1 {
                        continue; // vertical or degenerate
                    }
                    if x0 == x1 && y0 == y1 {
                        continue;
                    }
                    segs.push(seg(x0, y0, x1, y1));
                    break;
                }
            }
            let got = sweep_segments(&segs);
            let want = brute_force_intersections(&segs);
            assert!(
                same_set(&got, &want),
                "trial {trial}: sweep={:?} brute={:?}",
                point_set(&got),
                point_set(&want)
            );
        }
    }

    #[test]
    fn matches_brute_force_random_float() {
        // Continuous coordinates: proper crossings dominate, no coincidences.
        let mut rng = SplitMix64::new(0xC0FFEE);
        for trial in 0..3000 {
            let n = 2 + (rng.next_u64() % 8) as usize;
            let mut segs = Vec::new();
            for _ in 0..n {
                loop {
                    let x0 = rng.next_f64() * 20.0 - 10.0;
                    let y0 = rng.next_f64() * 20.0 - 10.0;
                    let x1 = rng.next_f64() * 20.0 - 10.0;
                    let y1 = rng.next_f64() * 20.0 - 10.0;
                    if x0 != x1 {
                        segs.push(seg(x0, y0, x1, y1));
                        break;
                    }
                }
            }
            let got = sweep_segments(&segs);
            let want = brute_force_intersections(&segs);
            assert!(same_set(&got, &want), "trial {trial} float mismatch");
        }
    }
}
