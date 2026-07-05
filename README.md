# polybool

Exact 2D boolean operations — **union, intersection, difference, and XOR** — on
regions whose boundary is a chain of straight line segments **and circular arcs**.

Most polygon-boolean libraries work in floating point and flatten arcs into many
short line segments. `polybool` takes a different stance:

- **Exact.** Every topological decision reduces to the sign of a polynomial in
  the input coordinates, evaluated exactly — so the *combinatorial* result is
  always correct, even on tangencies, coincident edges, and near-degenerate
  inputs. No `sqrt` is ever taken on the correctness path. See
  [the sqrt-free argument](docs/internals/exact-arithmetic.md).
- **Arc-preserving.** Circular arcs stay circular arcs through an operation — no
  tessellation into polylines. *(in progress; see [Status](#status))*
- **Generic over the number type.** Works with floating-point *or*
  fixed-point / integer coordinates via one small trait.
- **Zero dependencies.** The exact integer, interval filter, geometric
  predicates, and sweep are all in-house — a default `cargo build` pulls nothing
  but `core`/`alloc`/`std`.
- **Zero-copy input.** Connect an external buffer or FFI layout by implementing
  the `RegionSource` trait; the data is read in place. A plain-old-data `Region`
  type is included as the batteries-included default.

## How it works

A `Region` is a flat list of oriented `Contour`s with the convention
**CCW = solid, CW = hole**; "inside" is the non-zero winding rule. Under the
hood, correctness rests on two layers:

1. **An exact number core** — a signed integer (with an inline `i128` fast path
   and an arbitrary-precision fallback) and an exact dyadic value (`m·2^e`, which
   represents every `f64` and integer exactly), wrapped in a provably-conservative
   floating-point interval *filter*. Predicates run at ~float speed via the filter
   and fall back to exact arithmetic only when a sign is uncertain.
2. **An arrangement of the boundary edges** — split at every intersection, then
   classified by the exact non-zero winding rule and reconnected into oriented
   contours. Every ordering and in/out decision is an exact geometric predicate.

See the [internals documentation](docs/internals/) for the full story.

## Example

```rust
use polybool::prelude::*;

// Two overlapping 4×4 squares.
let a = Region::rectangle(0.0, 0.0, 4.0, 4.0);
let b = Region::square(2.0, 2.0, 4.0);

let union = a.union(&b).unwrap();
assert_eq!(union.area(), 28.0);   // 16 + 16 − 4 overlap

let xor = a.xor(&b).unwrap();
assert_eq!(xor.contours.len(), 2);    // outer boundary + a hole around the overlap

// Regions can have holes and be queried directly.
assert!(union.contains(1.0, 1.0));

// Circular arcs work the same way — a ring is a disk minus a smaller disk.
let ring = ArcRegion::disk(0, 0, 5).difference(&ArcRegion::disk(0, 0, 2));
assert!(ring.contains(3, 3) && !ring.contains(1, 1));  // in the ring / in the hole
```

All four operations — `union`, `intersection`, `difference`, `xor` — are
methods on both `Region` (straight edges) and `ArcRegion` (lines + circular
arcs). The straight-edged ops return a `Region`; the arc ops return an exact,
queryable `ExactArcRegion`.

## Status

Built incrementally against a milestone plan, each stage validated before the
next builds on it. **Complete and tested (zero dependencies, clippy-clean):**

- Exact number core — arbitrary-precision integer, exact dyadic values, and an
  interval filter cross-checked against exact arithmetic over a million inputs.
- Geometric predicates — filtered `orient2d`, `compare_xy`, and division-free
  segment intersection.
- Region data model — `Region`/`Contour`, the zero-copy `RegionSource` trait,
  exact `contains` (point-in-region) and area.
- The plane sweep — validated against a brute-force reference over ~10,000 random
  trials plus rectangles, grids, and concurrency.
- **The four boolean operations on straight-edged regions** — union,
  intersection, difference, XOR, with holes, multiple pieces, self-intersection
  rejection, and collinear-overlap handling. Validated by a membership oracle
  (~1M point checks over 400 random pairs) and exact area identities.

- **Exact circular-arc booleans** — `ArcRegion::{union, intersection,
  difference, xor}` compute the four operations on regions of circular arcs
  (rational circles), exactly and square-root-free, returning a queryable
  `ExactArcRegion`. Validated on overlapping/nested/disjoint/co-circular disks
  for all four ops plus a random-disk-pair fuzz.

**In progress:** wiring arcs to the public bulge API and vertical-edge support
(mixed arc+rectangle operands), exact chaining, and independent CGAL/sandwich
verification gates. See [docs/README.md](docs/README.md) for the breakdown.

## Documentation

- **[Usage](docs/usage/)** — user-facing guides *(growing with the API)*.
- **[Internals](docs/internals/)** — implementation notes:
  [exact arithmetic & the sqrt-free guarantee](docs/internals/exact-arithmetic.md),
  [the sweep line](docs/internals/sweep-and-labeling.md).

## License

Licensed under the [MIT License](LICENSE).
