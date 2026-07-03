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

1. **An exact number core** — an arbitrary-precision integer and an exact dyadic
   value (`m·2^e`, which represents every `f64` and integer exactly), wrapped in
   a provably-conservative floating-point interval *filter*. Predicates run at
   ~float speed via the filter and fall back to exact arithmetic only when a sign
   is uncertain.
2. **A Bentley–Ottmann plane sweep** over the boundary edges, whose every
   ordering decision is an exact geometric predicate.

See the [internals documentation](docs/internals/) for the full story.

## Example

What works today — building regions and exact queries:

```rust
use polybool::region::{Contour, Region};

// A 10×10 square with a 4×4 hole. Outer contour CCW = solid; inner CW = hole.
let mut region = Region::polygon(vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
region.push(Contour::polygon(vec![[3.0, 7.0], [7.0, 7.0], [7.0, 3.0], [3.0, 3.0]])); // CW → hole

assert!(region.contains_point(&1.0, &1.0));   // in the solid ring
assert!(!region.contains_point(&5.0, &5.0));  // inside the hole → outside the region
assert_eq!(region.area_f64(), 84.0);          // 100 − 16
```

The top-level boolean API (`region.union(&other)`, `intersection`, `difference`,
`xor`) is being built on the validated sweep engine — see [Status](#status).

## Status

Built incrementally against a milestone plan, each stage validated before the
next builds on it. **Complete and tested (zero dependencies, clippy-clean):**

- Exact number core — arbitrary-precision integer, exact dyadic values, and an
  interval filter cross-checked against exact arithmetic over a million inputs.
- Geometric predicates — filtered `orient2d`, `compare_xy`, and division-free
  segment intersection.
- Region data model — `Region`/`Contour`, the zero-copy `RegionSource` trait,
  exact `contains_point` and area.
- The plane sweep — validated against a brute-force reference over ~10,000 random
  trials plus rectangles, grids, and concurrency.

**In progress:** winding-number labeling and the four boolean operations
(lines), then circular-arc support. See [docs/README.md](docs/README.md) for the
per-milestone breakdown.

## Documentation

- **[Usage](docs/usage/)** — user-facing guides *(growing with the API)*.
- **[Internals](docs/internals/)** — implementation notes:
  [exact arithmetic & the sqrt-free guarantee](docs/internals/exact-arithmetic.md),
  [the sweep line](docs/internals/sweep-and-labeling.md).

## License

Licensed under the [MIT License](LICENSE).
