# Exact arithmetic and the sqrt-free guarantee

Every *topological* decision this library makes reduces to the **sign of a
polynomial** in the input coordinates. Getting those signs exactly right — even
when inputs are near-degenerate — is what makes the boolean output correct. This
page describes how that is done with zero external dependencies and no `sqrt`.

## The layers

| Type | File | Role |
|------|------|------|
| `BigInt` | [`src/int.rs`](../../src/int.rs) | signed integer with an inline `i128` fast path and an arbitrary-precision fallback; ring ops (`+ − ×`), compare, sign. **No division.** |
| `Exact` | [`src/exact.rs`](../../src/exact.rs) | exact dyadic value `mantissa · 2^exp`; represents every `f64` and integer exactly |
| `Interval` | [`src/interval.rs`](../../src/interval.rs) | conservative `f64` interval `[lo, hi]` — the fast-path filter |
| predicates | [`src/predicates.rs`](../../src/predicates.rs) | `orient2d`, `compare_xy`, segment intersection |

## Why dyadic values are exact for `f64`

An IEEE-754 double is, by definition, a dyadic rational: `mantissa · 2^exp` with
an integer mantissa and an integer exponent. So `Exact::from_f64` is **lossless**,
and sums/products of such values are computed exactly by aligning exponents
(a bit-shift, i.e. multiply by `2^k`) and operating on `BigInt` mantissas. No
information is ever lost, so the sign of any polynomial in `f64` inputs is exact.

For integer / fixed-point inputs every value has `exp = 0`, i.e. it is a pure
`BigInt`; the exponent only becomes non-zero to carry the fractional part of an
`f64`. Predicates need only `+ − ×` and sign — never division — so no rational
arithmetic is required on the correctness path.

## The filter: fast, and *provably* never wrong

Exact evaluation is correct but slow. So each predicate first evaluates in
`f64` interval arithmetic; if the resulting interval excludes zero, its sign is
certain and returned immediately. Only when the interval straddles zero do we
fall back to `Exact`.

The one rule that must never be violated: **the interval must always contain the
true real value.** We guarantee this without touching FPU rounding modes (which
`std` does not expose) by computing each bound with ordinary round-to-nearest and
then nudging it one ULP outward — `next_down` for the lower bound, `next_up` for
the upper. A round-to-nearest operation errs by less than half a ULP, so a full
ULP outward is a safe over-approximation. The filter is deliberately *loose*
(never tight-but-wrong).

This is the single most correctness-critical component, so it is tested by a
soundness property (`interval::tests::interval_contains_exact_and_signs_agree`)
that, over **1,000,000** random orient2d-shaped expressions, checks both that the
interval contains the exact value and that any *certain* sign matches the exact
sign.

## Homogeneous points for division-free intersections

A line–line intersection generally has rational coordinates not representable in
the input scalar (two integer segments can cross at a non-integer rational
point). We store such points in **homogeneous** coordinates `(x, y, w)` meaning
the affine point `(x/w, y/w)`, with `x, y, w: Exact` and the invariant `w > 0`.
The intersection is the cross product of the two lines — multiplications only,
**no division** — and predicates on homogeneous points stay polynomial sign
tests (`EPoint::orient2d` is a 3×3 determinant; `compare_xy` cross-multiplies).

## Looking ahead: arcs

Circle–circle intersection coordinates are `p + q√s` (a *one-root* number). The
sqrt-free guarantee extends to arcs by the predicate discipline described in the
plan (`docs/internals/predicates.md`, to come): locate events with
`side_of_arc` and order the sweep with `compare_arcs_right`, never by evaluating
`y = √(…)` at an arbitrary irrational x. That keeps every predicate a single
one-root sign and avoids nested radicals.
