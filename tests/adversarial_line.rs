//! Adversarial regression corpus for the line-only boolean (plan A1).
//!
//! Built by white-boxing the arrangement/classification/reconnection code and
//! targeting its assumptions: degree > 2 vertices, corner touches (pinch
//! points), anti-parallel shared edges, nested holes/islands, and large exact
//! coordinates. Frozen here as permanent regressions.

use polybool::{Contour, Op, Region};

/// Membership oracle over a quarter-integer grid (off all axis-aligned edges).
fn oracle(a: &Region<f64>, b: &Region<f64>, op: Op, lo: i64, hi: i64) {
    let r = polybool::boolean(a, b, op).expect("valid operands");
    for gx in lo..hi {
        for gy in lo..hi {
            let px = gx as f64 * 0.5 + 0.25;
            let py = gy as f64 * 0.5 + 0.25;
            let want = match op {
                Op::Union => a.contains_point(&px, &py) || b.contains_point(&px, &py),
                Op::Intersection => a.contains_point(&px, &py) && b.contains_point(&px, &py),
                Op::Difference => a.contains_point(&px, &py) && !b.contains_point(&px, &py),
                Op::Xor => a.contains_point(&px, &py) ^ b.contains_point(&px, &py),
            };
            assert_eq!(r.contains_point(&px, &py), want, "op {op:?} at ({px},{py})");
        }
    }
}

fn rect(x0: f64, y0: f64, w: f64, h: f64) -> Region<f64> {
    Region::polygon(vec![[x0, y0], [x0 + w, y0], [x0 + w, y0 + h], [x0, y0 + h]])
}

#[test]
fn corner_touch_union() {
    // Two unit squares sharing only the corner (1,1) — a degree-4 pinch point.
    let a = rect(0.0, 0.0, 1.0, 1.0);
    let b = rect(1.0, 1.0, 1.0, 1.0);
    let u = a.union(&b).unwrap();
    assert_eq!(u.area_f64(), 2.0);
    for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
        oracle(&a, &b, op, -2, 8);
    }
}

#[test]
fn diagonal_corner_touch() {
    // Two squares touching at a corner from opposite diagonal sides.
    let a = rect(0.0, 0.0, 2.0, 2.0);
    let b = rect(2.0, 2.0, 2.0, 2.0);
    let u = a.union(&b).unwrap();
    assert_eq!(u.area_f64(), 8.0);
    oracle(&a, &b, Op::Union, -2, 14);
}

#[test]
fn anti_parallel_shared_edge() {
    // A above the x-axis, B below, sharing the edge y = 0 with opposite
    // orientation. Union is a single 2×4 rectangle; the shared edge cancels.
    let a = rect(0.0, 0.0, 2.0, 2.0);
    let b = rect(0.0, -2.0, 2.0, 2.0);
    let u = a.union(&b).unwrap();
    assert_eq!(u.area_f64(), 8.0);
    assert_eq!(u.contours.len(), 1);
    for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
        oracle(&a, &b, op, -6, 6);
    }
}

#[test]
fn island_in_hole_membership() {
    // A region with a solid ring, a hole, and a solid island inside the hole.
    let mut r = Region::polygon(vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    // Hole [2,8]² (CW).
    r.push(Contour::polygon(vec![[2.0, 8.0], [8.0, 8.0], [8.0, 2.0], [2.0, 2.0]]));
    // Island [4,6]² (CCW).
    r.push(Contour::polygon(vec![[4.0, 4.0], [6.0, 4.0], [6.0, 6.0], [4.0, 6.0]]));
    assert!(r.contains_point(&1.0, &1.0), "solid ring");
    assert!(!r.contains_point(&3.0, &3.0), "hole");
    assert!(r.contains_point(&5.0, &5.0), "island");
    assert_eq!(r.area_f64(), 100.0 - 36.0 + 4.0);
}

#[test]
fn island_in_hole_boolean() {
    // Boolean where one operand has a hole with an island inside it.
    let mut a = Region::polygon(vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    a.push(Contour::polygon(vec![[2.0, 8.0], [8.0, 8.0], [8.0, 2.0], [2.0, 2.0]])); // hole
    a.push(Contour::polygon(vec![[4.0, 4.0], [6.0, 4.0], [6.0, 6.0], [4.0, 6.0]])); // island
    let b = rect(1.0, 1.0, 8.0, 8.0);
    for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
        oracle(&a, &b, op, -2, 22);
    }
}

#[test]
fn three_rectangles_common_corner() {
    // Three squares meeting at the origin corner (degree-6 arrangement vertex).
    let a = rect(-1.0, -1.0, 1.0, 1.0); // lower-left
    let b = rect(0.0, 0.0, 1.0, 1.0); // upper-right
    let ab = a.union(&b).unwrap();
    let c = rect(-1.0, 0.0, 1.0, 1.0); // upper-left
    // (A ∪ B) ∪ C, all meeting at origin.
    let u = ab.union(&c).unwrap();
    assert_eq!(u.area_f64(), 3.0);
    oracle(&ab, &c, Op::Union, -4, 4);
}

#[test]
fn large_integer_coordinates() {
    // Exactness under large coordinates where f64 arithmetic would be unreliable.
    let s = 1_000_000.0;
    let a = rect(0.0, 0.0, s, s);
    let b = rect(s / 2.0, s / 2.0, s, s);
    let u = a.union(&b).unwrap();
    // 2·s² − (s/2)² overlap = 2e12 − 2.5e11.
    assert_eq!(u.area_f64(), 2.0 * s * s - (s / 2.0) * (s / 2.0));
    // Intersection area = (s/2)².
    assert_eq!(a.intersection(&b).unwrap().area_f64(), (s / 2.0) * (s / 2.0));
}

#[test]
fn incremental_union_of_many_rectangles() {
    // Fold many overlapping rectangles into one region via repeated union,
    // feeding each result back in as input (a round-trip stress test). At the
    // end, a point is inside iff it is inside any of the rectangles.
    let mut rng_state: u64 = 0xA11CE;
    let mut next = || {
        rng_state = rng_state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (rng_state >> 33) as i64
    };
    let rects: Vec<Region<f64>> = (0..12)
        .map(|_| {
            let x0 = (next() % 8) as f64;
            let y0 = (next() % 8) as f64;
            let w = (1 + next() % 4) as f64;
            let h = (1 + next() % 4) as f64;
            rect(x0, y0, w, h)
        })
        .collect();

    let mut acc = rects[0].clone();
    for r in &rects[1..] {
        acc = acc.union(r).unwrap();
    }

    for gx in -2..26 {
        for gy in -2..26 {
            let px = gx as f64 * 0.5 + 0.25;
            let py = gy as f64 * 0.5 + 0.25;
            let want = rects.iter().any(|r| r.contains_point(&px, &py));
            assert_eq!(acc.contains_point(&px, &py), want, "at ({px},{py})");
        }
    }
}

#[test]
fn identity_roundtrip() {
    // Union with the empty region is the identity; the result re-ingests cleanly.
    let a = rect(0.0, 0.0, 4.0, 4.0);
    let b = rect(2.0, 2.0, 4.0, 4.0);
    let u = a.union(&b).unwrap();
    let u2 = u.union(&Region::new()).unwrap();
    for gx in -2..16 {
        for gy in -2..16 {
            let px = gx as f64 * 0.5 + 0.25;
            let py = gy as f64 * 0.5 + 0.25;
            assert_eq!(u.contains_point(&px, &py), u2.contains_point(&px, &py));
        }
    }
    assert_eq!(u.area_f64(), u2.area_f64());
}

#[test]
fn empty_results() {
    let a = rect(0.0, 0.0, 1.0, 1.0);
    let b = rect(5.0, 5.0, 1.0, 1.0);
    assert!(a.intersection(&b).unwrap().contours.is_empty());
    // A − A = empty.
    assert!(a.difference(&a).unwrap().contours.is_empty());
    // A ⊕ A = empty.
    assert!(a.xor(&a).unwrap().contours.is_empty());
}
