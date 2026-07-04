# Arc geometry (exact, square-root-free)

The arc side of the library. Everything here is exact and never evaluates a
floating `sqrt`; the answer to *"can you intersect two arcs without a square
root?"* is realized concretely in [`src/arc.rs`](../../src/arc.rs).

## One-root numbers

Circle intersection coordinates have the form `p + q√s` (`p, q, s` rational) — a
*one-root number* ([`src/oneroot.rs`](../../src/oneroot.rs)). The key operation
is `OneRoot::sign`, which decides the sign **without evaluating `√s`** by squaring
with sign tracking. Same-extension arithmetic (`+ − ×`) covers one circle pair;
`compare_cross` decides the sign of `p + m√s₁ − n√s₂` across two *different*
extensions (two squarings) — needed to compare points from different pairs.

## Circle and arc primitives

- `Circle { cx, cy, r2 }` — rational center and rational squared radius (the
  exact-friendly canonical form).
- `ArcPoint { x, y, w }` — a homogeneous point whose coordinates may be one-root;
  rational points embed with `q = 0`.
- `circle_circle` / `line_circle` — exact intersection via the **radical line**
  (linear, rational) reduced to one quadratic; classifies None / Tangent / Two /
  Same by the exact discriminant sign.
- `Arc { circle, start, end, ccw }` — an arc on a rational circle. `Arc::contains`
  tests angular span membership using orientation predicates about the center
  (minor/major arc handling) — **no `atan2`**.
- `line_arc` / `arc_arc` — segment∩arc and arc∩arc, the circle intersections
  filtered to the relevant spans.

## Predicates that stay single-extension

- `ArcPoint::side_of_circle` — sign of `|P−C|² − r²` (outside / on / inside). With
  `P` one-root and the circle rational, this is a single one-root sign — no
  nested radicals.
- `MonoArc::side_of_point` (**side_of_arc**) — is a point above/below an
  x-monotone arc piece: `side_of_circle` combined with the branch (upper/lower).
- `ArcPoint::compare_xy` — event ordering across extensions (via `compare_cross`).

This is the **predicate discipline** from the plan review: the sweep is located
with `side_of_arc` and point comparisons, never by evaluating `y = √(…)` at an
arbitrary irrational x — so no nested radicals ever arise.

## x-monotone subdivision

`Arc::x_monotone_pieces` splits an arc at its leftmost/rightmost extrema — which
are **one-root** points `(cx ∓ √r2, cy)`, generally irrational — into pieces each
lying on one branch. It handles 0/1/2 interior extrema and derives each piece's
branch exactly.

## Mixed line/arc regions

`ArcRegion` ([`src/arcregion.rs`](../../src/arcregion.rs)) is a set of contours
whose edges are lines or arcs. `contains_point` composes the line-segment ray
winding and the arc ray winding under one convention, giving an exact non-zero
winding membership test (validated on disks, annuli, and stadiums). This is both
the classification primitive and the membership oracle for the arc boolean.

## Status

All of the above is built and tested. The remaining work is the **assembly**: a
mixed line/arc boolean operation (split at intersections → classify atomic pieces
→ reconnect preserving arcs), which the sweep-based labeling (`side_of_arc`
ordering + incremental winding) makes exact.
