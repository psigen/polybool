//! Exact boolean operations on mixed line/arc regions (the `arcboolean` module).
//!
//! Built in stages (see the plan). So far: Stage 2 (atomic-piece representation,
//! x-monotone decomposition, the uniform one-root winding evaluator, dedup),
//! Stage 3 (classification — rational side-points + winding + interior-on-left
//! orientation), and Stage 4 (mutual-intersection splitting + co-circular
//! overlap → `classify_split`, the general classification front end). What
//! remains is reconnection into an exact `ExactArcRegion` (Stage 5+).
//!
//! Discipline (keeps everything single-radical): atomic arcs are x-monotone
//! pieces on **rational** circles; straight atoms retain their **rational**
//! supporting line; membership is decided at rational points via monotone
//! x-range winding (`compare_x`), never angular containment on one-root endpoints.

use crate::arc::{circle_circle, line_circle, ArcPoint, Branch, Circle, CircleIntersection, MonoArc};
use crate::arcregion::{ArcRegion, Edge};
use crate::boolean::Op;
use crate::exact::Exact;
use crate::geom::EPoint;
use crate::oneroot::OneRoot;
use core::cmp::Ordering;

/// A rational supporting line `A·x + B·y + K = 0`, retained on straight atoms so
/// intersections use the exact line even after endpoints become one-root.
#[derive(Clone, Debug)]
pub(crate) struct Line {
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
pub(crate) enum Atom {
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
pub(crate) fn atoms_winding(atoms: &[Atom], px: &Exact, py: &Exact) -> i32 {
    atoms.iter().map(|a| a.ray_winding(px, py)).sum()
}

/// Non-zero-winding membership of an atom set.
#[allow(dead_code)]
pub(crate) fn atoms_contains(atoms: &[Atom], px: &Exact, py: &Exact) -> bool {
    atoms_winding(atoms, px, py) != 0
}

/// Extract the directed atoms of a region: straight edges → `Seg` (with rational
/// line), arcs → x-monotone `Mono` pieces (splitting at irrational extrema).
pub(crate) fn extract_atoms(r: &ArcRegion) -> Vec<Atom> {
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
pub(crate) fn dedup_atoms(atoms: Vec<Atom>) -> Vec<Atom> {
    let mut out: Vec<Atom> = Vec::new();
    for a in atoms {
        if !out.iter().any(|b| same_geometry(&a, b)) {
            out.push(a);
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Stage 3: classification (S6).
// ---------------------------------------------------------------------------

fn op_f(op: Op, a: bool, b: bool) -> bool {
    match op {
        Op::Union => a || b,
        Op::Intersection => a && b,
        Op::Difference => a && !b,
        Op::Xor => a ^ b,
    }
}

/// A straight atom that is vertical (its supporting line has `B = 0`).
fn is_vertical(a: &Atom) -> bool {
    matches!(a, Atom::Seg { line, .. } if line.b.sign() == Ordering::Equal)
}

/// The atom's endpoints ordered by x.
fn atom_x_range(a: &Atom) -> (ArcPoint, ArcPoint) {
    match a {
        Atom::Seg { p, q, .. } => {
            if ArcPoint::compare_x(p, q) == Ordering::Greater {
                (q.clone(), p.clone())
            } else {
                (p.clone(), q.clone())
            }
        }
        Atom::Mono(m) => {
            let (l, h) = m.x_range();
            (l.clone(), h.clone())
        }
    }
}

/// A rational abscissa `xr` as an `ArcPoint` (for x-comparisons).
fn xr_as_point(xr: &Exact) -> ArcPoint {
    ArcPoint {
        x: OneRoot::rational(xr.clone()),
        y: OneRoot::rational(Exact::zero()),
        w: Exact::one(),
    }
}

fn mk_rational_point(x: Exact, y: Exact, w: Exact) -> ArcPoint {
    if w.sign() == Ordering::Less {
        ArcPoint { x: OneRoot::rational(-x), y: OneRoot::rational(-y), w: -w }
    } else {
        ArcPoint { x: OneRoot::rational(x), y: OneRoot::rational(y), w }
    }
}

/// Does the atom's x-span contain `xr`?
fn atom_covers_x(a: &Atom, xr_pt: &ArcPoint) -> bool {
    let (lo, hi) = atom_x_range(a);
    ArcPoint::compare_x(xr_pt, &lo) != Ordering::Less
        && ArcPoint::compare_x(xr_pt, &hi) != Ordering::Greater
}

/// The point on the atom at abscissa `xr` (its y there). `None` for a vertical
/// segment.
fn atom_y_at(a: &Atom, xr: &Exact) -> Option<ArcPoint> {
    match a {
        Atom::Seg { line, .. } => {
            if line.b.sign() == Ordering::Equal {
                return None; // vertical
            }
            // y = −(A·xr + K)/B ; homogeneous (xr·B, −(A·xr+K), B).
            let x_num = xr * &line.b;
            let y_num = -(&(&line.a * xr) + &line.k);
            Some(mk_rational_point(x_num, y_num, line.b.clone()))
        }
        Atom::Mono(m) => match line_circle(&Exact::one(), &Exact::zero(), &(-xr.clone()), &m.circle) {
            CircleIntersection::Two(p, q) => [p, q].into_iter().find(|pc| {
                let above_center = pc.y.sub(&OneRoot::rational(&m.circle.cy * &pc.w)).sign();
                match m.branch {
                    Branch::Upper => above_center == Ordering::Greater,
                    Branch::Lower => above_center == Ordering::Less,
                }
            }),
            CircleIntersection::Tangent(pc) => Some(pc), // xr at an extremum
            _ => None,
        },
    }
}

/// A rational y as an `ArcPoint` (for y-comparisons).
fn y_point(m: &Exact) -> ArcPoint {
    ArcPoint {
        x: OneRoot::rational(Exact::zero()),
        y: OneRoot::rational(m.clone()),
        w: Exact::one(),
    }
}

/// A rational x as an `ArcPoint` (for x-comparisons).
fn x_point(m: &Exact) -> ArcPoint {
    ArcPoint {
        x: OneRoot::rational(m.clone()),
        y: OneRoot::rational(Exact::zero()),
        w: Exact::one(),
    }
}

/// A dyadic strictly between the coordinates of two points, found by **exact
/// dyadic bisection** with exact `compare` verification. Handles homogeneous
/// (w ≠ 1) and one-root coordinates, and converges even for arbitrarily close
/// values (unlike f64 bisection, which stalls when the gap is sub-ULP).
///
/// `coord` extracts the affine coordinate as f64 (for the initial bracket) and
/// `cmp` is the exact comparator; `mk` builds a point at a rational coordinate.
fn dyadic_between<CF, CM, MK>(lo: &ArcPoint, hi: &ArcPoint, coord: CF, cmp: CM, mk: MK) -> Exact
where
    CF: Fn(&ArcPoint) -> f64,
    CM: Fn(&ArcPoint, &ArcPoint) -> Ordering,
    MK: Fn(&Exact) -> ArcPoint,
{
    let two = Exact::from_i64(2);
    // Dyadic bracket [a, b] with a ≤ lo ≤ hi ≤ b, widened until exact.
    let mut a = Exact::from_f64(coord(lo).min(coord(hi)) - 1.0);
    let mut b = Exact::from_f64(coord(lo).max(coord(hi)) + 1.0);
    while cmp(&mk(&a), lo) == Ordering::Greater {
        a = &a - &two;
    }
    while cmp(hi, &mk(&b)) == Ordering::Greater {
        b = &b + &two;
    }
    for _ in 0..4096 {
        let m = (&a + &b).half();
        let mp = mk(&m);
        let lo_lt = cmp(lo, &mp) == Ordering::Less;
        let m_lt_hi = cmp(&mp, hi) == Ordering::Less;
        if lo_lt && m_lt_hi {
            return m;
        }
        if !lo_lt {
            a = m;
        } else {
            b = m;
        }
    }
    panic!("dyadic_between did not converge (values not strictly ordered?)");
}

fn rational_between_pts_y(lo: &ArcPoint, hi: &ArcPoint) -> Exact {
    dyadic_between(lo, hi, |p| p.to_f64().1, ArcPoint::compare_y, y_point)
}

fn rational_between_pts_x(lo: &ArcPoint, hi: &ArcPoint) -> Exact {
    dyadic_between(lo, hi, |p| p.to_f64().0, ArcPoint::compare_x, x_point)
}

/// Smallest bad y strictly inside the open interval `(lo, hi)`, if any.
fn first_bad_in(lo: &ArcPoint, hi: &ArcPoint, bad: &[Exact]) -> Option<Exact> {
    let mut best: Option<Exact> = None;
    for bv in bad {
        let bp = y_point(bv);
        if ArcPoint::compare_y(lo, &bp) == Ordering::Less
            && ArcPoint::compare_y(&bp, hi) == Ordering::Less
            && best.as_ref().is_none_or(|s| bv < s)
        {
            best = Some(bv.clone());
        }
    }
    best
}

/// A rational side-point y in the face just above/below `pe` (bounded by
/// `neighbor` if present), avoiding the bad y-values (circle-center levels and
/// rational vertex y's) where the winding evaluator sits on a ray-through-vertex.
fn side_y(pe: &ArcPoint, neighbor: Option<&ArcPoint>, above: bool, bad: &[Exact]) -> Exact {
    match neighbor {
        Some(n) => {
            let (lo, hi) = if above { (pe, n) } else { (n, pe) };
            match first_bad_in(lo, hi, bad) {
                Some(b) => rational_between_pts_y(lo, &y_point(&b)),
                None => rational_between_pts_y(lo, hi),
            }
        }
        None => {
            let step = if above { 2.0 } else { -2.0 };
            let mut c = Exact::from_f64(pe.to_f64().1 + step);
            loop {
                let cp = y_point(&c);
                let beyond = if above {
                    ArcPoint::compare_y(pe, &cp) == Ordering::Less
                } else {
                    ArcPoint::compare_y(&cp, pe) == Ordering::Less
                };
                if beyond && !bad.iter().any(|x| x == &c) {
                    return c;
                }
                c = if above { &c + &Exact::one() } else { &c - &Exact::one() };
            }
        }
    }
}

/// Rational y-values a side-point must avoid: every circle-center y and every
/// rational-affine endpoint y.
fn collect_bad_ys(atoms: &[Atom]) -> Vec<Exact> {
    let mut ys: Vec<Exact> = Vec::new();
    let mut push = |y: Exact| {
        if !ys.iter().any(|e| e == &y) {
            ys.push(y);
        }
    };
    let rational_y = |pt: &ArcPoint| -> Option<Exact> {
        if pt.w == Exact::one() && pt.y.q.sign() == Ordering::Equal {
            Some(pt.y.p.clone())
        } else {
            None
        }
    };
    for a in atoms {
        match a {
            Atom::Mono(m) => {
                push(m.circle.cy.clone());
                if let Some(y) = rational_y(&m.start) {
                    push(y);
                }
                if let Some(y) = rational_y(&m.end) {
                    push(y);
                }
            }
            Atom::Seg { p, q, .. } => {
                if let Some(y) = rational_y(p) {
                    push(y);
                }
                if let Some(y) = rational_y(q) {
                    push(y);
                }
            }
        }
    }
    ys
}

/// Re-orient atom `e` so the result interior is on its left. `interior_above`
/// means the region lies on the +y side of the piece; a piece traversed with
/// increasing x has its +y side on the left.
fn orient_atom(e: &Atom, interior_above: bool) -> Atom {
    match e {
        Atom::Seg { line, p, q } => {
            let (lo, hi) = if ArcPoint::compare_x(p, q) == Ordering::Greater {
                (q.clone(), p.clone())
            } else {
                (p.clone(), q.clone())
            };
            let (p, q) = if interior_above { (lo, hi) } else { (hi, lo) };
            Atom::Seg { line: line.clone(), p, q }
        }
        Atom::Mono(m) => {
            let (lo, hi) = m.x_range();
            let (lo, hi) = (lo.clone(), hi.clone());
            let inc_x = interior_above;
            // Upper piece increasing-x is clockwise; Lower increasing-x is CCW.
            let ccw = match m.branch {
                Branch::Upper => !inc_x,
                Branch::Lower => inc_x,
            };
            let (start, end) = if inc_x { (lo, hi) } else { (hi, lo) };
            Atom::Mono(MonoArc { circle: m.circle.clone(), start, end, branch: m.branch, ccw })
        }
    }
}

/// Classify one arrangement atom against the two operands; return it oriented
/// interior-on-left if it is on the result boundary. (Vertical segments are
/// handled from a later stage; for now they are unsupported here.)
#[allow(clippy::too_many_arguments)]
fn classify_atom(
    e: &Atom,
    a_atoms: &[Atom],
    b_atoms: &[Atom],
    all: &[Atom],
    op: Op,
    bad: &[Exact],
) -> Option<Atom> {
    assert!(!is_vertical(e), "vertical segment classification not yet implemented");
    let (lo, hi) = atom_x_range(e);
    let xr = rational_between_pts_x(&lo, &hi);
    let pe = atom_y_at(e, &xr)?;
    let xr_pt = xr_as_point(&xr);

    // Immediate vertical neighbors of E at xr.
    let mut above: Option<ArcPoint> = None;
    let mut below: Option<ArcPoint> = None;
    for f in all {
        if is_vertical(f) || !atom_covers_x(f, &xr_pt) {
            continue;
        }
        if let Some(pf) = atom_y_at(f, &xr) {
            match ArcPoint::compare_y(&pf, &pe) {
                Ordering::Greater => {
                    if above.as_ref().is_none_or(|a| ArcPoint::compare_y(&pf, a) == Ordering::Less) {
                        above = Some(pf);
                    }
                }
                Ordering::Less => {
                    if below.as_ref().is_none_or(|b| ArcPoint::compare_y(&pf, b) == Ordering::Greater) {
                        below = Some(pf);
                    }
                }
                Ordering::Equal => {} // E itself, or a coincident atom
            }
        }
    }

    let y_above = side_y(&pe, above.as_ref(), true, bad);
    let y_below = side_y(&pe, below.as_ref(), false, bad);

    let in_above = op_f(
        op,
        atoms_winding(a_atoms, &xr, &y_above) != 0,
        atoms_winding(b_atoms, &xr, &y_above) != 0,
    );
    let in_below = op_f(
        op,
        atoms_winding(a_atoms, &xr, &y_below) != 0,
        atoms_winding(b_atoms, &xr, &y_below) != 0,
    );
    if in_above == in_below {
        return None;
    }
    Some(orient_atom(e, in_above))
}

// ---------------------------------------------------------------------------
// Stage 4: mutual-intersection splitting + same-circle overlap (S3).
// ---------------------------------------------------------------------------

/// Is point `pc` on atom `a` (inclusive of endpoints)?
fn atom_on(a: &Atom, pc: &ArcPoint) -> bool {
    let within = |x: Ordering, y: Ordering| x == Ordering::Equal || y == Ordering::Equal || x != y;
    match a {
        Atom::Seg { p, q, .. } => {
            within(ArcPoint::compare_x(pc, p), ArcPoint::compare_x(pc, q))
                && within(ArcPoint::compare_y(pc, p), ArcPoint::compare_y(pc, q))
        }
        Atom::Mono(m) => {
            let (lo, hi) = m.x_range();
            if ArcPoint::compare_x(pc, lo) == Ordering::Less
                || ArcPoint::compare_x(pc, hi) == Ordering::Greater
            {
                return false;
            }
            let ac = pc.y.sub(&OneRoot::rational(&m.circle.cy * &pc.w)).sign();
            match m.branch {
                Branch::Upper => ac != Ordering::Less,
                Branch::Lower => ac != Ordering::Greater,
            }
        }
    }
}

/// Intersection of two rational lines (`None` if parallel).
fn line_line_cross(l1: &Line, l2: &Line) -> Option<ArcPoint> {
    let w = &(&l1.a * &l2.b) - &(&l2.a * &l1.b);
    if w.sign() == Ordering::Equal {
        return None;
    }
    let x = &(&l2.k * &l1.b) - &(&l1.k * &l2.b);
    let y = &(&l2.a * &l1.k) - &(&l1.a * &l2.k);
    Some(mk_rational_point(x, y, w))
}

fn circle_x_pts(cx: CircleIntersection) -> Vec<ArcPoint> {
    match cx {
        CircleIntersection::Two(p, q) => vec![p, q],
        CircleIntersection::Tangent(p) => vec![p],
        _ => Vec::new(),
    }
}

/// Candidate cut points where atoms `a` and `b` meet (mutual intersections; for
/// co-circular arcs, each other's endpoints so overlaps become identical pieces).
fn atom_atom_cuts(a: &Atom, b: &Atom) -> Vec<ArcPoint> {
    if let (Atom::Mono(m1), Atom::Mono(m2)) = (a, b) {
        if circle_eq(&m1.circle, &m2.circle) {
            // Co-circular: cut at each other's x-range endpoints.
            let (l1, h1) = m1.x_range();
            let (l2, h2) = m2.x_range();
            return vec![l1.clone(), h1.clone(), l2.clone(), h2.clone()];
        }
    }
    let pts = match (a, b) {
        (Atom::Seg { line: l1, .. }, Atom::Seg { line: l2, .. }) => {
            line_line_cross(l1, l2).into_iter().collect()
        }
        (Atom::Seg { line, .. }, Atom::Mono(m)) | (Atom::Mono(m), Atom::Seg { line, .. }) => {
            circle_x_pts(line_circle(&line.a, &line.b, &line.k, &m.circle))
        }
        (Atom::Mono(m1), Atom::Mono(m2)) => circle_x_pts(circle_circle(&m1.circle, &m2.circle)),
    };
    pts.into_iter()
        .filter(|pc| atom_on(a, pc) && atom_on(b, pc))
        .collect()
}

/// A sub-piece of atom `a` between x-ordered endpoints `p1` (left) and `p2`.
fn sub_atom(a: &Atom, p1: &ArcPoint, p2: &ArcPoint) -> Atom {
    match a {
        Atom::Seg { line, .. } => Atom::Seg { line: line.clone(), p: p1.clone(), q: p2.clone() },
        Atom::Mono(m) => Atom::Mono(MonoArc {
            circle: m.circle.clone(),
            start: p1.clone(),
            end: p2.clone(),
            branch: m.branch,
            ccw: m.ccw,
        }),
    }
}

/// Split atom `a` at the interior cut points (from `cuts`) into monotone pieces.
fn split_atom(a: &Atom, cuts: &[ArcPoint]) -> Vec<Atom> {
    let (lo, hi) = atom_x_range(a);
    let mut interior: Vec<ArcPoint> = cuts
        .iter()
        .filter(|pc| atom_on(a, pc) && !ap_same(pc, &lo) && !ap_same(pc, &hi))
        .cloned()
        .collect();
    interior.sort_by(ArcPoint::compare_x);
    interior.dedup_by(|p, q| ap_same(p, q));
    if interior.is_empty() {
        return vec![a.clone()];
    }
    let mut xs = vec![lo];
    xs.extend(interior);
    xs.push(hi);
    xs.windows(2).map(|w| sub_atom(a, &w[0], &w[1])).collect()
}

/// Full classification with mutual-intersection splitting: the general boolean
/// front end (up to reconnection). Returns the selected atoms oriented
/// interior-on-left. Assumes vertical straight edges are absent (Stage 5).
pub(crate) fn classify_split(a: &ArcRegion, b: &ArcRegion, op: Op) -> Vec<Atom> {
    let a_atoms = extract_atoms(a);
    let b_atoms = extract_atoms(b);

    let mut a_cuts: Vec<Vec<ArcPoint>> = vec![Vec::new(); a_atoms.len()];
    let mut b_cuts: Vec<Vec<ArcPoint>> = vec![Vec::new(); b_atoms.len()];
    for (i, ea) in a_atoms.iter().enumerate() {
        for (j, eb) in b_atoms.iter().enumerate() {
            let cuts = atom_atom_cuts(ea, eb);
            for pc in cuts {
                a_cuts[i].push(pc.clone());
                b_cuts[j].push(pc);
            }
        }
    }

    let mut all: Vec<Atom> = Vec::new();
    for (i, ea) in a_atoms.iter().enumerate() {
        all.extend(split_atom(ea, &a_cuts[i]));
    }
    for (j, eb) in b_atoms.iter().enumerate() {
        all.extend(split_atom(eb, &b_cuts[j]));
    }
    let all = dedup_atoms(all);
    let bad = collect_bad_ys(&all);
    // Winding is evaluated on the ORIGINAL (unsplit) operand atoms.
    all.iter()
        .filter_map(|e| classify_atom(e, &a_atoms, &b_atoms, &all, op, &bad))
        .collect()
}

// ---------------------------------------------------------------------------
// Stage 5: reconnection into oriented contours (S7).
// ---------------------------------------------------------------------------

/// The directed endpoints (start, end) of an atom in its traversal direction.
fn atom_endpoints(a: &Atom) -> (ArcPoint, ArcPoint) {
    match a {
        Atom::Seg { p, q, .. } => (p.clone(), q.clone()),
        Atom::Mono(m) => (m.start.clone(), m.end.clone()),
    }
}

/// Chain selected, interior-on-left atoms into closed contours. Degree-2 case
/// (each vertex has one incoming and one outgoing selected edge); high-degree
/// pinches use the first unused continuation for now (angular ordering is a later
/// refinement).
pub(crate) fn reconnect(edges: &[Atom]) -> Vec<Vec<Atom>> {
    // Deduplicate vertices exactly.
    let mut verts: Vec<ArcPoint> = Vec::new();
    let mut vid = |p: &ArcPoint| -> usize {
        if let Some(i) = verts.iter().position(|v| ap_same(v, p)) {
            i
        } else {
            verts.push(p.clone());
            verts.len() - 1
        }
    };
    let de: Vec<(usize, usize)> = edges
        .iter()
        .map(|e| {
            let (s, t) = atom_endpoints(e);
            (vid(&s), vid(&t))
        })
        .collect();

    let mut out_edges: Vec<Vec<usize>> = vec![Vec::new(); verts.len()];
    for (i, (s, _)) in de.iter().enumerate() {
        out_edges[*s].push(i);
    }

    let mut used = vec![false; edges.len()];
    let mut contours: Vec<Vec<Atom>> = Vec::new();
    for start in 0..edges.len() {
        if used[start] {
            continue;
        }
        let mut contour = Vec::new();
        let mut cur = start;
        let first_v = de[start].0;
        loop {
            used[cur] = true;
            contour.push(edges[cur].clone());
            let v = de[cur].1;
            if v == first_v {
                break;
            }
            match out_edges[v].iter().find(|&&e| !used[e]) {
                Some(&n) => cur = n,
                None => break, // dangling (shouldn't happen for a valid result)
            }
        }
        contours.push(contour);
    }
    contours
}

/// Compute a boolean and return the result as oriented contours of atoms.
pub(crate) fn boolean_contours(a: &ArcRegion, b: &ArcRegion, op: Op) -> Vec<Vec<Atom>> {
    reconnect(&classify_split(a, b, op))
}

/// The exact result of a boolean: oriented contours of atoms (rational circles /
/// lines, one-root endpoints). Queryable exactly at rational points.
#[derive(Clone, Debug, Default)]
pub struct ExactArcRegion {
    pub(crate) contours: Vec<Vec<Atom>>,
}

impl ExactArcRegion {
    /// True when the result has no contours (e.g. `A − A`, or a disjoint `A ∩ B`).
    pub fn is_empty(&self) -> bool {
        self.contours.is_empty()
    }

    /// Number of oriented boundary contours in the result.
    pub fn num_contours(&self) -> usize {
        self.contours.len()
    }

    /// Exact non-zero-winding membership at a rational query point (ergonomic
    /// form taking coordinates by value).
    pub fn contains(&self, x: impl Into<Exact>, y: impl Into<Exact>) -> bool {
        self.contains_point(&x.into(), &y.into())
    }

    /// Exact non-zero-winding membership at a rational query point.
    pub fn contains_point(&self, px: &Exact, py: &Exact) -> bool {
        let wn: i32 = self
            .contours
            .iter()
            .flat_map(|c| c.iter())
            .map(|a| a.ray_winding(px, py))
            .sum();
        wn != 0
    }

    /// Lossy `ArcRegion` (f64-rounded endpoints; arcs keep their exact rational
    /// circle). For interop/rendering — does not round-trip exactly.
    pub fn to_arcregion(&self) -> ArcRegion {
        let f = |v: f64| Exact::from_f64(v);
        let contours = self
            .contours
            .iter()
            .map(|c| {
                c.iter()
                    .map(|a| match a {
                        Atom::Seg { p, q, .. } => {
                            let (px, py) = p.to_f64();
                            let (qx, qy) = q.to_f64();
                            Edge::Line {
                                p: EPoint::affine(f(px), f(py)),
                                q: EPoint::affine(f(qx), f(qy)),
                            }
                        }
                        Atom::Mono(m) => {
                            let (sx, sy) = m.start.to_f64();
                            let (ex, ey) = m.end.to_f64();
                            Edge::Arc(crate::arc::Arc {
                                circle: m.circle.clone(),
                                start: EPoint::affine(f(sx), f(sy)),
                                end: EPoint::affine(f(ex), f(ey)),
                                ccw: m.ccw,
                            })
                        }
                    })
                    .collect()
            })
            .collect();
        ArcRegion { contours }
    }
}

/// Compute an exact boolean of two arc regions.
pub fn boolean(a: &ArcRegion, b: &ArcRegion, op: Op) -> ExactArcRegion {
    ExactArcRegion { contours: boolean_contours(a, b, op) }
}

/// Classify two operands with NO mutual edge intersections (trivial ops:
/// `A ∪ ∅`, `A − ∅`, `A ∩ F` with F strictly enclosing A, …). Returns the
/// selected atoms oriented interior-on-left. Full mutual-intersection splitting
/// arrives in Stage 4.
#[allow(dead_code)]
pub(crate) fn classify_no_split(a: &ArcRegion, b: &ArcRegion, op: Op) -> Vec<Atom> {
    let a_atoms = extract_atoms(a);
    let b_atoms = extract_atoms(b);
    let mut all = a_atoms.clone();
    all.extend(b_atoms.clone());
    let all = dedup_atoms(all);
    let bad = collect_bad_ys(&all);
    all.iter()
        .filter_map(|e| classify_atom(e, &a_atoms, &b_atoms, &all, op, &bad))
        .collect()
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
        r.push_disk(ex(0, 1), ex(0, 1), ex(2, 1), true);
        check_matches(&r, -6, 6);
    }

    #[test]
    fn atoms_reproduce_annulus_membership() {
        let mut r = ArcRegion::new();
        r.push_disk(ex(0, 1), ex(0, 1), ex(3, 1), true);
        r.push_disk(ex(0, 1), ex(0, 1), ex(1, 1), false);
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

    /// Assert the selected atoms' membership matches an expected region.
    fn check_selected(sel: &[Atom], expected: &ArcRegion, lo: i64, hi: i64) {
        for gx in lo..hi {
            for gy in lo..hi {
                let px = ex(gx * 2 + 1, 8);
                let py = ex(gy * 2 + 1, 8);
                assert_eq!(
                    atoms_contains(sel, &px, &py),
                    expected.contains_point(&px, &py),
                    "selected membership at ({gx}, {gy})"
                );
            }
        }
    }

    fn disk(cx: i64, cy: i64, r: i64) -> ArcRegion {
        let mut a = ArcRegion::new();
        a.push_disk(ex(cx, 1), ex(cy, 1), ex(r, 1), true);
        a
    }

    #[test]
    fn trivial_union_and_difference_with_empty() {
        let a = disk(0, 0, 2);
        let empty = ArcRegion::new();
        check_selected(&classify_no_split(&a, &empty, Op::Union), &a, -6, 6);
        check_selected(&classify_no_split(&a, &empty, Op::Difference), &a, -6, 6);
    }

    #[test]
    fn trivial_intersection_with_enclosing_disk() {
        // A ∩ F where F strictly contains A → A.
        let a = disk(0, 0, 2);
        let f = disk(0, 0, 9);
        check_selected(&classify_no_split(&a, &f, Op::Intersection), &a, -6, 6);
        // F ∩ A (order swapped) → also A.
        check_selected(&classify_no_split(&f, &a, Op::Intersection), &a, -6, 6);
        // A ∪ F (F ⊃ A) → F.
        check_selected(&classify_no_split(&a, &f, Op::Union), &f, -12, 12);
    }

    #[test]
    fn trivial_intersection_stadium_in_disk() {
        // A stadium ∩ a big enclosing disk → the stadium (exercises line atoms).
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
        let stadium = ArcRegion {
            contours: vec![vec![
                line((0, -1), (4, -1)),
                Edge::Arc(right_cap),
                line((4, 1), (0, 1)),
                Edge::Arc(left_cap),
            ]],
        };
        let f = disk(2, 0, 10);
        check_selected(&classify_no_split(&stadium, &f, Op::Intersection), &stadium, -3, 8);
    }

    /// Membership oracle for the full (split) classification: selected-atom
    /// membership must equal `op(inA, inB)` at every generic point.
    fn check_op(a: &ArcRegion, b: &ArcRegion, op: Op, lo: i64, hi: i64) {
        let sel = classify_split(a, b, op);
        for gx in lo..hi {
            for gy in lo..hi {
                let px = ex(gx * 2 + 1, 8);
                let py = ex(gy * 2 + 1, 8);
                let want = op_f(op, a.contains_point(&px, &py), b.contains_point(&px, &py));
                assert_eq!(
                    atoms_contains(&sel, &px, &py),
                    want,
                    "op {op:?} at ({gx}, {gy})"
                );
            }
        }
    }

    #[test]
    fn overlapping_disks_all_ops() {
        // Two disks meeting at (1, ±√3).
        let a = disk(0, 0, 2);
        let b = disk(2, 0, 2);
        for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
            check_op(&a, &b, op, -10, 18);
        }
    }

    #[test]
    fn cocircular_identical_disks() {
        // A and A: co-circular overlap must resolve. A ∪ A = A, A ∩ A = A,
        // A − A = ∅, A ⊕ A = ∅.
        let a = disk(0, 0, 2);
        check_op(&a, &a, Op::Union, -6, 6);
        check_op(&a, &a, Op::Intersection, -6, 6);
        check_op(&a, &a, Op::Difference, -6, 6);
        check_op(&a, &a, Op::Xor, -6, 6);
    }

    #[test]
    fn nested_disks_difference_makes_hole() {
        // Big disk minus a small interior disk (no touching) → annulus.
        let big = disk(0, 0, 5);
        let small = disk(0, 0, 2);
        check_op(&big, &small, Op::Difference, -12, 12);
        check_op(&big, &small, Op::Intersection, -12, 12);
    }

    fn closed(cs: &[Vec<Atom>]) -> bool {
        cs.iter().all(|c| {
            !c.is_empty() && {
                let (fs, _) = atom_endpoints(&c[0]);
                let (_, le) = atom_endpoints(c.last().unwrap());
                ap_same(&fs, &le)
            }
        })
    }
    fn flatten(cs: &[Vec<Atom>]) -> Vec<Atom> {
        cs.iter().flatten().cloned().collect()
    }
    /// Membership of the reconnected contours must still match `op(inA, inB)`.
    fn check_contour_membership(a: &ArcRegion, b: &ArcRegion, op: Op, cs: &[Vec<Atom>], lo: i64, hi: i64) {
        let flat = flatten(cs);
        for gx in lo..hi {
            for gy in lo..hi {
                let px = ex(gx * 2 + 1, 8);
                let py = ex(gy * 2 + 1, 8);
                let want = op_f(op, a.contains_point(&px, &py), b.contains_point(&px, &py));
                assert_eq!(atoms_contains(&flat, &px, &py), want, "op {op:?} at ({gx},{gy})");
            }
        }
    }

    #[test]
    fn reconnect_overlapping_disks() {
        let a = disk(0, 0, 2);
        let b = disk(2, 0, 2);
        let u = boolean_contours(&a, &b, Op::Union);
        assert!(closed(&u), "union closed");
        assert_eq!(u.len(), 1, "union is one contour");
        check_contour_membership(&a, &b, Op::Union, &u, -10, 18);

        let i = boolean_contours(&a, &b, Op::Intersection);
        assert!(closed(&i), "lens closed");
        assert_eq!(i.len(), 1, "lens is one contour");
        check_contour_membership(&a, &b, Op::Intersection, &i, -10, 18);
    }

    #[test]
    fn reconnect_nested_and_disjoint() {
        // Annulus (big − small) → outer + hole = 2 contours.
        let big = disk(0, 0, 5);
        let small = disk(0, 0, 2);
        let ann = boolean_contours(&big, &small, Op::Difference);
        assert!(closed(&ann));
        assert_eq!(ann.len(), 2, "annulus is two contours");
        check_contour_membership(&big, &small, Op::Difference, &ann, -12, 12);

        // Disjoint disks union → 2 contours.
        let d1 = disk(0, 0, 2);
        let d2 = disk(6, 0, 2);
        let u = boolean_contours(&d1, &d2, Op::Union);
        assert!(closed(&u));
        assert_eq!(u.len(), 2, "disjoint union is two contours");
        check_contour_membership(&d1, &d2, Op::Union, &u, -6, 18);
    }

    #[test]
    fn fuzz_random_disk_pairs_all_ops() {
        // Random disk pairs across all four ops: reconnected contours must be
        // closed, cover every selected atom, and preserve op(inA, inB) membership.
        crate::rng::deadline(120, || {
            let mut rng = crate::rng::SplitMix64::new(0xD15C);
            for _ in 0..40 {
                let a = disk(rng.range_i64(-3, 3), rng.range_i64(-3, 3), rng.range_i64(1, 4));
                let b = disk(rng.range_i64(-3, 3), rng.range_i64(-3, 3), rng.range_i64(1, 4));
                for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
                    let sel = classify_split(&a, &b, op);
                    let cs = reconnect(&sel);
                    assert!(closed(&cs), "closed op {op:?}");
                    assert_eq!(flatten(&cs).len(), sel.len(), "all atoms used op {op:?}");
                    for gx in -12..12 {
                        for gy in -12..12 {
                            let px = ex(gx * 2 + 1, 8);
                            let py = ex(gy * 2 + 1, 8);
                            let want =
                                op_f(op, a.contains_point(&px, &py), b.contains_point(&px, &py));
                            assert_eq!(atoms_contains(&sel, &px, &py), want, "op {op:?}");
                        }
                    }
                }
            }
        });
    }

    #[test]
    fn xregion_api_and_lossy_export() {
        let a = disk(0, 0, 3);
        let b = disk(3, 0, 3);
        // Exact ExactArcRegion membership matches op at generic rational points.
        for op in [Op::Union, Op::Intersection, Op::Difference, Op::Xor] {
            let r = boolean(&a, &b, op);
            for gx in -12..18 {
                for gy in -12..12 {
                    let px = ex(gx * 2 + 1, 8);
                    let py = ex(gy * 2 + 1, 8);
                    let want = op_f(op, a.contains_point(&px, &py), b.contains_point(&px, &py));
                    assert_eq!(r.contains_point(&px, &py), want, "exact ExactArcRegion op {op:?}");
                }
            }
        }
        // Lossy f64 export agrees at points well away from the boundary.
        let u = boolean(&a, &b, Op::Union).to_arcregion();
        for (px, py, inside) in [
            (ex(0, 1), ex(1, 1), true),    // (0,1) inside A
            (ex(3, 1), ex(1, 1), true),    // (3,1) inside B
            (ex(-5, 1), ex(0, 1), false),  // far left, outside
            (ex(8, 1), ex(0, 1), false),   // far right, outside
        ] {
            assert_eq!(u.contains_point(&px, &py), inside, "lossy at ({px:?},{py:?})");
        }
    }

    #[test]
    fn dedup_collapses_doubly_listed_boundary() {
        // A disk listed twice → dedup halves the atom count.
        let mut r = ArcRegion::new();
        r.push_disk(ex(0, 1), ex(0, 1), ex(2, 1), true);
        r.push_disk(ex(0, 1), ex(0, 1), ex(2, 1), true); // identical contour
        let atoms = extract_atoms(&r);
        let n = atoms.len();
        let deduped = dedup_atoms(atoms);
        assert_eq!(deduped.len() * 2, n, "duplicates collapse");
        // And the deduped single copy still matches a single disk's membership.
        let mut single = ArcRegion::new();
        single.push_disk(ex(0, 1), ex(0, 1), ex(2, 1), true);
        for gy in [1i64, 3, -3, 5] {
            let py = ex(gy, 4);
            assert_eq!(
                atoms_contains(&deduped, &ex(1, 4), &py),
                single.contains_point(&ex(1, 4), &py)
            );
        }
    }
}

