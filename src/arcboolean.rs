//! Exact boolean operations on mixed line/arc regions (the `arcboolean` module).
//!
//! Built in stages (see the plan). This file currently holds Stage 2: the
//! atomic-piece representation, x-monotone decomposition, the uniform winding
//! evaluator (works on **one-root** endpoints), and coincident-atom dedup.
//!
//! Discipline (keeps everything single-radical): atomic arcs are x-monotone
//! pieces on **rational** circles; straight atoms retain their **rational**
//! supporting line; membership is decided at rational points via monotone
//! x-range winding (`compare_x`), never angular containment on one-root endpoints.

use crate::arc::{ArcPoint, Circle, MonoArc};
use crate::arcregion::{ArcRegion, Edge};
use crate::exact::Exact;
use crate::geom::EPoint;
use crate::oneroot::OneRoot;
use core::cmp::Ordering;

/// A rational supporting line `A·x + B·y + K = 0`, retained on straight atoms so
/// intersections use the exact line even after endpoints become one-root.
#[derive(Clone, Debug)]
pub struct Line {
    pub a: Exact,
    pub b: Exact,
    pub k: Exact,
}

impl Line {
    /// The line through two affine (rational) points.
    pub fn through(p: &EPoint, q: &EPoint) -> Line {
        let a = &p.y - &q.y;
        let b = &q.x - &p.x;
        let k = -(&(&a * &p.x) + &(&b * &p.y));
        Line { a, b, k }
    }
}

/// A directed atomic arrangement piece: a straight segment (with its rational
/// line support) or an x-monotone arc piece. Endpoints may be one-root.
#[derive(Clone, Debug)]
pub enum Atom {
    Seg { line: Line, p: ArcPoint, q: ArcPoint },
    Mono(MonoArc),
}

impl Atom {
    /// Signed rightward-ray winding contribution at rational `(px, py)`.
    pub fn ray_winding(&self, px: &Exact, py: &Exact) -> i32 {
        match self {
            Atom::Mono(m) => m.ray_winding(px, py),
            Atom::Seg { line, p, q } => seg_ray_winding(line, p, q, px, py),
        }
    }
}

/// Winding contribution of a directed straight atom `p→q` (rational line support,
/// one-root endpoints). The standard `wn_PnPoly` rule: an upward crossing to the
/// right of the query is `+1`, a downward crossing `−1`.
fn seg_ray_winding(line: &Line, p: &ArcPoint, q: &ArcPoint, px: &Exact, py: &Exact) -> i32 {
    // Is an endpoint at or below the ray height `py`? (endpoint.y ≤ py)
    let below = |pt: &ArcPoint| pt.y.sub(&OneRoot::rational(py * &pt.w)).sign() != Ordering::Greater;
    let (pb, qb) = (below(p), below(q));
    if pb == qb {
        // Both endpoints on the same side (or horizontal) → no upward/downward crossing.
        return 0;
    }
    // Crossing of the line with y = py: A·x + B·py + K = 0 ⇒ x = −(B·py + K)/A.
    // Homogeneous numerator/denominator (A ≠ 0 here, since a horizontal segment
    // has pb == qb and returned above).
    let mut xnum = -(&(&line.b * py) + &line.k);
    let mut wden = line.a.clone();
    if wden.sign() == Ordering::Less {
        xnum = -xnum;
        wden = -wden;
    }
    // Strictly to the right of px: xnum/wden > px ⇔ xnum − px·wden > 0 (wden > 0).
    if (&xnum - &(px * &wden)).sign() != Ordering::Greater {
        return 0;
    }
    // Upward crossing (p below, q above) → +1; downward → −1.
    if pb && !qb {
        1
    } else {
        -1
    }
}

/// Total winding number of a set of atoms at a rational query point.
pub fn atoms_winding(atoms: &[Atom], px: &Exact, py: &Exact) -> i32 {
    atoms.iter().map(|a| a.ray_winding(px, py)).sum()
}

/// Non-zero-winding membership of an atom set.
pub fn atoms_contains(atoms: &[Atom], px: &Exact, py: &Exact) -> bool {
    atoms_winding(atoms, px, py) != 0
}

/// Extract the directed atoms of a region: straight edges → `Seg` (with rational
/// line), arcs → x-monotone `Mono` pieces (splitting at irrational extrema).
pub fn extract_atoms(r: &ArcRegion) -> Vec<Atom> {
    let mut atoms = Vec::new();
    for contour in &r.contours {
        for edge in contour {
            match edge {
                Edge::Line { p, q } => atoms.push(Atom::Seg {
                    line: Line::through(p, q),
                    p: ArcPoint::from_epoint(p),
                    q: ArcPoint::from_epoint(q),
                }),
                Edge::Arc(arc) => {
                    for m in arc.x_monotone_pieces() {
                        atoms.push(Atom::Mono(m));
                    }
                }
            }
        }
    }
    atoms
}

fn circle_eq(a: &Circle, b: &Circle) -> bool {
    a.cx == b.cx && a.cy == b.cy && a.r2 == b.r2
}

fn ap_same(a: &ArcPoint, b: &ArcPoint) -> bool {
    ArcPoint::compare_x(a, b) == Ordering::Equal && ArcPoint::compare_y(a, b) == Ordering::Equal
}

/// Do two atoms cover the identical geometric piece (ignoring direction)?
fn same_geometry(a: &Atom, b: &Atom) -> bool {
    match (a, b) {
        (Atom::Seg { p: p1, q: q1, .. }, Atom::Seg { p: p2, q: q2, .. }) => {
            (ap_same(p1, p2) && ap_same(q1, q2)) || (ap_same(p1, q2) && ap_same(q1, p2))
        }
        (Atom::Mono(m1), Atom::Mono(m2)) => {
            if !circle_eq(&m1.circle, &m2.circle) || m1.branch != m2.branch {
                return false;
            }
            let (l1, h1) = m1.x_range();
            let (l2, h2) = m2.x_range();
            ap_same(l1, l2) && ap_same(h1, h2)
        }
        _ => false,
    }
}

/// Remove coincident atoms, keeping one representative of each geometric piece.
/// (Full boolean dedup also folds owners/transitions; here it just collapses a
/// doubly-listed boundary — the Stage 2 concern.)
pub fn dedup_atoms(atoms: Vec<Atom>) -> Vec<Atom> {
    let mut out: Vec<Atom> = Vec::new();
    for a in atoms {
        if !out.iter().any(|b| same_geometry(&a, b)) {
            out.push(a);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arc::Arc;
    use crate::int::BigInt;

    fn ex(n: i64, den: i64) -> Exact {
        let e = match den {
            1 => 0,
            2 => -1,
            4 => -2,
            8 => -3,
            _ => panic!("dyadic only"),
        };
        Exact::new(BigInt::from_i64(n), e)
    }

    /// Assert an atom decomposition reproduces the region's own membership at a
    /// grid of generic dyadic points (ray height avoids the y=cy junction lines).
    fn check_matches(r: &ArcRegion, lo: i64, hi: i64) {
        let atoms = extract_atoms(r);
        for gx in lo..hi {
            for gy in lo..hi {
                // eighth-integer offsets: never land on integer junction y's.
                let px = ex(gx * 2 + 1, 8);
                let py = ex(gy * 2 + 1, 8);
                assert_eq!(
                    atoms_contains(&atoms, &px, &py),
                    r.contains_point(&px, &py),
                    "atom membership at ({gx}/8-ish, {gy}/8-ish)"
                );
            }
        }
    }

    #[test]
    fn atoms_reproduce_disk_membership() {
        let mut r = ArcRegion::new();
        r.push_circle(&ex(0, 1), &ex(0, 1), &ex(2, 1), true);
        check_matches(&r, -6, 6);
    }

    #[test]
    fn atoms_reproduce_annulus_membership() {
        let mut r = ArcRegion::new();
        r.push_circle(&ex(0, 1), &ex(0, 1), &ex(3, 1), true);
        r.push_circle(&ex(0, 1), &ex(0, 1), &ex(1, 1), false);
        check_matches(&r, -8, 8);
    }

    #[test]
    fn atoms_reproduce_stadium_membership() {
        // Rectangle [0,4]×[-1,1] with unit semicircular caps.
        let e = ex;
        let right_cap = Arc::from_center(
            EPoint::affine(e(4, 1), e(-1, 1)),
            EPoint::affine(e(4, 1), e(1, 1)),
            e(4, 1),
            e(0, 1),
            true,
        );
        let left_cap = Arc::from_center(
            EPoint::affine(e(0, 1), e(1, 1)),
            EPoint::affine(e(0, 1), e(-1, 1)),
            e(0, 1),
            e(0, 1),
            true,
        );
        let line = |p: (i64, i64), q: (i64, i64)| Edge::Line {
            p: EPoint::affine(e(p.0, 1), e(p.1, 1)),
            q: EPoint::affine(e(q.0, 1), e(q.1, 1)),
        };
        let contour = vec![
            line((0, -1), (4, -1)),
            Edge::Arc(right_cap),
            line((4, 1), (0, 1)),
            Edge::Arc(left_cap),
        ];
        let r = ArcRegion { contours: vec![contour] };
        // Rows at y=±1 are junctions; the eighth-offset grid avoids them.
        check_matches(&r, -3, 8);
    }

    #[test]
    fn dedup_collapses_doubly_listed_boundary() {
        // A disk listed twice → dedup halves the atom count.
        let mut r = ArcRegion::new();
        r.push_circle(&ex(0, 1), &ex(0, 1), &ex(2, 1), true);
        r.push_circle(&ex(0, 1), &ex(0, 1), &ex(2, 1), true); // identical contour
        let atoms = extract_atoms(&r);
        let n = atoms.len();
        let deduped = dedup_atoms(atoms);
        assert_eq!(deduped.len() * 2, n, "duplicates collapse");
        // And the deduped single copy still matches a single disk's membership.
        let mut single = ArcRegion::new();
        single.push_circle(&ex(0, 1), &ex(0, 1), &ex(2, 1), true);
        for gy in [1i64, 3, -3, 5] {
            let py = ex(gy, 4);
            assert_eq!(
                atoms_contains(&deduped, &ex(1, 4), &py),
                single.contains_point(&ex(1, 4), &py)
            );
        }
    }
}
