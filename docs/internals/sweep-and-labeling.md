# The sweep line

The engine underneath the boolean operations is a Bentley–Ottmann plane sweep.
As of milestone M4 it *reports* intersections; labeling and reconnection build on
it in M5–M7.

## Algorithm (M4)

See [`src/sweep.rs`](../../src/sweep.rs). We sweep **left-to-right** (increasing
x, ties increasing y) using de Berg's event-point handling:

1. **Event queue** — a `BTreeMap` keyed by exact lexicographic point order. Every
   segment contributes its left and right endpoints; intersection points are
   added as they are discovered. Coincident events merge automatically (same key).
2. **Status** — the segments currently crossing the sweep line, ordered
   bottom-to-top by their y at the sweep position. At each event point `p` we
   gather:
   - `U(p)` — segments whose left endpoint is `p`,
   - `L(p)` — segments whose right endpoint is `p` (found in the status),
   - `C(p)` — segments containing `p` in their interior (found in the status).

   If `|U ∪ L ∪ C| ≥ 2`, `p` is a meeting point and is reported. We remove
   `L ∪ C`, reinsert `U ∪ C` in their order just to the right of `p`, and test the
   newly adjacent pairs for intersections to the right of `p`.

## Why the comparator is exact and vertical-safe

The status order is decided entirely by `EPoint::orient2d` relative to the event
point `p` — never by evaluating "y at x", which would need division and would be
undefined for a vertical segment:

- To place an inserting segment `s` (which passes through `p`) against a status
  member `t`, we test `orient2d(t.a, t.b, p)`: `Ccw` ⇒ `p` (hence `s`) is above
  `t`; `Cw` ⇒ below.
- If that is `Collinear`, then `t` also passes through `p`, and we break the tie
  by the outgoing direction (slope) via `orient2d(p, s.b, t.b)`.

Because a vertical segment `t` still gives a well-defined `orient2d(t.a, t.b, p)`,
verticals need no special case. This is verified on rectangles and grids.

## Complexity

The status is a `Vec` with linear insertion — O(n²) overall. This is
correctness-first; a balanced structure (AVL / order-maintenance skip list) is
the M14 performance optimization. It does not affect results.

## Validation

`sweep_segments` is checked against a brute-force O(n²) reference
(`brute_force_intersections`) over ~10,000 random trials (integer-grid and
continuous coordinates, with and without verticals) plus structured
rectangle/grid cases and hand-built concurrency/shared-endpoint/T-junction tests.

## Known gaps (closed in later milestones)

- **Collinear overlap** — two segments sharing a sub-segment are currently
  reported only at their endpoints. Full overlap handling (stacking + winding)
  arrives with the boolean labeling (M7) and its degeneracy corpus (A1).
