# Getting started

`polybool` computes exact boolean operations — **union, intersection,
difference, XOR** — on 2D regions bounded by straight segments and circular arcs.

Bring the everyday types into scope with the prelude:

```rust
use polybool::prelude::*;
```

## Straight-edged regions

A [`Region`] is a flat list of oriented [`Contour`]s, with the convention
**CCW = solid, CW = hole** and the non-zero winding rule for "inside".

Build one from a polygon, or from the axis-aligned constructors:

```rust
use polybool::prelude::*;

let a = Region::rectangle(0.0, 0.0, 4.0, 4.0);        // lower-left (0,0), 4×4
let b = Region::square(2.0, 2.0, 4.0);                // lower-left (2,2), side 4
let c = Region::polygon(vec![[0.0, 0.0], [3.0, 0.0], [0.0, 3.0]]);  // a triangle
```

The four operations are methods; each returns a new `Region` (wrapped in a
`Result`, because the line boolean validates its operands for self-intersection):

```rust
use polybool::prelude::*;
let a = Region::rectangle(0.0, 0.0, 4.0, 4.0);
let b = Region::square(2.0, 2.0, 4.0);

let u = a.union(&b).unwrap();
let i = a.intersection(&b).unwrap();
let d = a.difference(&b).unwrap();
let x = a.xor(&b).unwrap();

assert_eq!(u.area(), 28.0);           // unsigned enclosed area (16 + 16 − 4)
assert_eq!(i.area(), 4.0);            // the 2×2 overlap
assert!(u.contains(1.0, 1.0));        // exact point-in-region test
```

Useful queries on a `Region`:

- `area()` — unsigned enclosed area (`f64`); `signed_area()` keeps the sign
  (negative for a net-CW region); `signed_area_2x()` is the **exact** doubled
  area as an [`Exact`].
- `contains(x, y)` — exact point-in-region test by the non-zero winding rule.

## Regions with circular arcs

An [`ArcRegion`] has the same four operations, but its boundary edges may be
circular arcs on rational circles. The simplest builder is a disk:

```rust
use polybool::prelude::*;

// A ring = a disk minus a smaller concentric disk.
let ring = ArcRegion::disk(0, 0, 5).difference(&ArcRegion::disk(0, 0, 2));

assert!(ring.contains(3, 3));    // inside the ring
assert!(!ring.contains(1, 1));   // inside the hole → outside
```

Coordinates accept anything that converts into [`Exact`] — integers or `f64`
literals — so `disk(0, 0, 5)` and `disk(1.5, -0.5, 2.0)` both work.

The arc operations return an [`ExactArcRegion`]: the **exact** result, with
rational supporting circles/lines and one-root (`p + q√s`) endpoints. It answers
`contains(x, y)` exactly, reports `is_empty()` / `num_contours()`, and offers a
lossy `to_arcregion()` for rendering/interop.

> **Query-point contract.** `contains` uses a rightward ray and must not pass
> through a boundary vertex. For disks built by `disk`/`hole`, the two
> semicircle arcs meet at `y = center_y`, so query with a `y` off that line
> (as above) for a well-defined answer.

## Zero-copy input

You don't have to copy your geometry into a `Region`. Implement the
[`RegionSource`] / [`ContourSource`] traits on your own buffer or FFI layout and
the data is read in place — see [`src/traits.rs`](../../src/traits.rs).

## Where to next

- [Internals](../internals/) — the exactness arguments and algorithms:
  [exact arithmetic & the sqrt-free guarantee](../internals/exact-arithmetic.md),
  [the boolean pipeline](../internals/boolean.md),
  [arc geometry](../internals/arc-geometry.md).

[`Region`]: ../../src/region.rs
[`Contour`]: ../../src/region.rs
[`ArcRegion`]: ../../src/arcregion.rs
[`ExactArcRegion`]: ../../src/arcboolean.rs
[`Exact`]: ../../src/exact.rs
[`RegionSource`]: ../../src/traits.rs
[`ContourSource`]: ../../src/traits.rs
