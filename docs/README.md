# polybool documentation

Two separate tracks:

- **[usage/](usage/)** — user-facing guides. Example-first; how to build regions
  and run boolean operations. Start with [getting-started](usage/getting-started.md).
- **[internals/](internals/)** — technical implementation notes. The math, the
  exactness arguments, and the algorithm, so correctness claims are auditable.

The library performs exact boolean operations (union, intersection, difference,
XOR) on 2D regions whose boundary is a chain of straight segments and circular
arcs. It has **zero required upstream dependencies**.

## Status

Built incrementally against the milestone plan. Currently complete:

- **M0–M2** — exact number core: arbitrary-precision integer, exact dyadic
  values (`m·2^e`, exact for every `f64` and integer), a provably-conservative
  interval filter, and filtered exact line predicates (`orient2d`, `compare_xy`,
  segment intersection). See [internals/exact-arithmetic.md](internals/exact-arithmetic.md).
- **M3** — region data model: `Region`/`Contour` (CCW = solid, CW = hole), the
  zero-copy `RegionSource`/`ContourSource` traits, exact `contains_point`
  (winding number) and exact signed area.
- **M4** — Bentley–Ottmann sweep reporting all intersections, validated against a
  brute-force O(n²) reference over ~10,000 random trials plus rectangles/grids.
  Handles verticals and concurrency. See
  [internals/sweep-and-labeling.md](internals/sweep-and-labeling.md).
- **M5–M7** — the four boolean operations on straight-edged regions: validity
  checking, arrangement + exact winding classification, and reconnection into
  oriented contours (with holes, multiple pieces, and collinear-overlap
  handling). Validated by a membership oracle and exact area identities. See
  [internals/boolean.md](internals/boolean.md).
- **A1** — adversarial line corpus (`tests/adversarial_line.rs`): corner/pinch
  touches, degree-6 vertices, anti-parallel shared edges, island-in-hole,
  large-coordinate exactness, incremental-union round-trips.

- **M8–M11 (arc geometry)** — the complete exact arc toolkit: one-root numbers
  (sqrt-free sign + cross-extension compare), circle/line/arc intersection
  yielding one-root points verified *exactly on-circle*, angular containment
  (no `atan2`), `side_of_circle` / `side_of_arc` predicates, x-monotone
  subdivision (at irrational extrema), and mixed line/arc `ArcRegion` with exact
  point-in-region. See [internals/arc-geometry.md](internals/arc-geometry.md).
  This is the concrete answer to "intersect two arcs without a square root."

All of the above with **zero dependencies** and clippy-clean under `-D warnings`.
82 tests passing.

**In progress:** the arc *boolean* assembly — threading the arc primitives
through split → classify → reconnect (preserving arcs). All primitives are done;
the sweep-based labeling is the remaining integration.
